"""One-way, irreversible porosity model. No moving mesh or lifetime calibration."""

import numpy as np
import electrical
import runlog
from fem import gradients
from materials import UM


class Porosity:
    def __init__(self, c, xy, cu, sol, sigma, failure):
        self.c = c
        self.xy = xy
        self.cu = cu
        self.tri = sol[1]
        self.volume = gradients(xy, cu)[1] * c.depth * UM
        self.fraction = np.zeros(len(cu))
        self.sigma = sigma
        self.failure = failure
        self.initial = sol[-1]["resistance_mOhm"] if failure else None
        self.crossing = None
        self.records = []

    def __call__(self, density, row):
        # Relax irreversibly toward the local excess vacancy fraction.
        c = self.c
        runlog.stage("DAMAGE", f"step {len(self.records)+1}, t={row['time_s']:g} s")
        target = np.maximum(1 - density[self.tri].mean(axis=1) - c.nucleation, 0)
        self.fraction += -np.expm1(-c.duration / c.steps / c.growth_time) * np.maximum(
            target - self.fraction, 0
        )
        runlog.finite("porosity", self.fraction)
        if self.fraction.min() < 0 or self.fraction.max() > 1:
            raise ValueError("Porosity outside [0,1]")
        previous = self.records[-1]["void_volume_um3"] if self.records else 0
        volume = float(self.volume @ self.fraction / UM**3)
        row.update(
            growth_um3_s=(volume - previous) / (c.duration / c.steps),
            void_volume_um3=volume,
            peak_porosity=float(self.fraction.max()),
        )
        if self.failure:
            runlog.stage(
                "DAMAGE/DC", f"step {len(self.records)+1}, t={row['time_s']:g} s"
            )
            damaged = self.sigma * np.maximum(1 - self.fraction, 1e-6)
            result = electrical.solve(c, self.xy, self.cu, "scipy", False, damaged)[-1]
            ratio = result["resistance_mOhm"] / self.initial - 1
            row.update(
                electrical_error=result["max_balance_error"],
                resistance_mOhm=result["resistance_mOhm"],
                resistance_change=ratio,
            )
            if self.crossing is None and ratio >= c.failure_fraction:
                self.crossing = row["time_s"]
        self.records.append(row.copy())

    def export(self, folder):
        import csv
        import meshio
        import matplotlib.pyplot as plt

        with (folder / "damage.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=self.records[0])
            writer.writeheader()
            writer.writerows(self.records)
        used = np.unique(self.cu)
        points = self.xy[used]
        meshio.write_points_cells(
            folder / "damage.vtu",
            np.column_stack((points * UM, np.zeros(len(points)))),
            [("triangle", self.tri)],
            cell_data={"New_porosity": [self.fraction]},
        )
        fig, (ax, curve) = plt.subplots(2, 1, figsize=(9, 7), layout="constrained")
        field = ax.tripcolor(
            *points.T,
            self.tri,
            facecolors=100 * self.fraction,
            cmap="magma",
            vmin=0,
            vmax=max(1e-10, 100 * self.fraction.max()),
        )
        ax.set(
            aspect="equal",
            xlabel="x (µm)",
            ylabel="z (µm)",
            title="New porosity at final time",
        )
        fig.colorbar(field, ax=ax, label="Volume fraction (%)")
        t = [0] + [r["time_s"] for r in self.records]
        curve.plot(t, [0] + [r["void_volume_um3"] for r in self.records])
        curve.set(xlabel="Time (s)", ylabel="New void volume (µm³)")
        fig.savefig(folder / "damage.png", dpi=160)
        plt.close(fig)
        return dict(
            new_void_volume_um3=self.records[-1]["void_volume_um3"],
            peak_porosity=self.records[-1]["peak_porosity"],
            threshold_time_s=self.crossing,
            final_resistance_change=self.records[-1].get("resistance_change"),
        )
