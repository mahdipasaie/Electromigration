import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

from materials import UM


def picture(path, c, xy, cu, gap, solution):
    fig, axes = plt.subplots(2, 1, figsize=(10, 9), layout="constrained")

    def frame(ax):
        ax.set_aspect("equal")
        ax.set(
            xlim=(0, c.length),
            ylim=(-c.rail, c.height + c.rail),
            xlabel="x (µm)",
            ylabel="z (µm)",
        )
        ax.tick_params(labelsize=9)

    for ax in axes:
        frame(ax)
    ax = axes[0]
    for group, color in [(gap, "#dae5ed"), (cu, "#edac74")]:
        ax.add_collection(
            PolyCollection(
                xy[group], facecolors=color, edgecolors="#29394780", linewidths=0.18
            )
        )
    ax.set_title(
        f"Copper and dielectric   /   {len(cu) + len(gap):,} triangles", loc="left"
    )
    ax = axes[1]
    if solution is None:
        ax.triplot(*xy.T, cu, lw=0.38, color="#98502e")
        ax.triplot(*xy.T, gap, lw=0.3, color="#5d7694")
        ax.set_xlim(c.centres[0] - 3, c.centres[0] + 3)
        ax.set_ylim(c.height / 2 - 2, c.height / 2 + 2)
        ax.set_title("Left via mesh detail", loc="left")
    else:
        p, t, _v, j, s = solution
        ax.set_facecolor("#e5edf3")
        mag = np.linalg.norm(j, axis=1) / 1e9
        colors = ax.tripcolor(
            *p.T,
            t,
            facecolors=mag,
            cmap="inferno",
            vmin=0,
            vmax=1.6 * c.current / (c.depth * c.rail * UM**2) / 1e9,
        )
        fig.colorbar(
            colors, ax=ax, shrink=0.75, label="Current density (GA/m²)", extend="max"
        )
        ax.set_title("Inlet at upper left   /   Outlet at lower right", loc="left")
        for key, x in zip(["left_percent", "right_percent"], c.centres):
            ax.text(
                x,
                c.height * 0.77,
                f"{s[key]:.2f}%",
                color="white",
                ha="center",
                bbox={"fc": "#162539", "ec": "none", "pad": 4},
            )
    fig.suptitle(
        f"Two copper vias    |    Pitch {c.pitch:g} µm    |    Void radius {c.radius:g} µm",
        fontsize=16,
        weight="bold",
        color="#19314a",
    )
    fig.savefig(path, dpi=165)
    plt.close(fig)


def export(path, solution, source=None, sigma=None):
    import meshio

    p, t, v, j, _ = solution
    meshio.write_points_cells(
        path,
        np.column_stack((p * UM, np.zeros(len(p)))),
        [("triangle", t)],
        point_data={"Voltage_V": v},
        cell_data={
            **({"Conductivity_S_m": [sigma]} if sigma is not None else {}),
            "J_A_per_m2": [np.column_stack((j, np.zeros(len(j))))],
            **({"Joule_W_per_m3": [source]} if source is not None else {}),
        },
    )


def temperature(folder, c, xy, cells, rise, q):
    import meshio

    meshio.write_points_cells(
        folder / "thermal.vtu",
        np.column_stack((xy * UM, np.zeros(len(xy)))),
        [("triangle", cells)],
        point_data={"Temperature_K": rise + c.sink, "Rise_K": rise},
        cell_data={"Source_W_m3": [q]},
    )
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    field = ax.tripcolor(*xy.T, cells, rise * 1000, shading="gouraud", cmap="inferno")
    ax.set(
        aspect="equal",
        xlabel="x (µm)",
        ylabel="z (µm)",
        title=f"Steady temperature rise above {c.sink:g} K",
    )
    fig.colorbar(field, ax=ax, label="Temperature rise (mK)")
    fig.savefig(folder / "temperature.png", dpi=160)
    plt.close(fig)


def stress_maps(folder, xy, cells, u, fields):
    import meshio

    # Match existing VTU convention: first two coordinates represent x and z.
    meshio.write_points_cells(
        folder / "mechanics.vtu",
        np.column_stack((xy * UM, np.zeros(len(xy)))),
        [("triangle", cells)],
        point_data={"Displacement_m": np.column_stack((u, np.zeros(len(u))))},
        cell_data={k: [v] for k, v in fields.items()},
    )
    fig, axes = plt.subplots(3, 1, figsize=(10, 12), layout="constrained")
    for ax, title in zip(
        axes,
        [
            "Displacement magnitude",
            "von Mises stress",
            "Hydrostatic stress (tension positive)",
        ],
    ):
        ax.set(aspect="equal", xlabel="x (µm)", ylabel="z (µm)", title=title)
    plot = axes[0].tripcolor(
        *xy.T, cells, np.linalg.norm(u, axis=1) * 1e9, shading="gouraud", cmap="viridis"
    )
    fig.colorbar(plot, ax=axes[0], label="nm")
    for ax, key in zip(axes[1:], ["von_Mises_Pa", "hydrostatic_Pa"]):
        values = fields[key] / 1e6
        limit = max(abs(values).max(), 1e-12)
        signed = key == "hydrostatic_Pa"
        plot = ax.tripcolor(
            *xy.T,
            cells,
            facecolors=values,
            cmap="RdBu_r" if signed else "magma",
            vmin=-limit if signed else 0,
            vmax=limit,
        )
        fig.colorbar(plot, ax=ax, label="MPa")
    fig.savefig(folder / "mechanics.png", dpi=160)
    plt.close(fig)


def concentration(folder, sol, density, flux):
    import meshio

    points, tri = sol[:2]
    meshio.write_points_cells(
        folder / "transport.vtu",
        np.column_stack((points * UM, np.zeros(len(points)))),
        [("triangle", tri)],
        point_data={"Relative_density": density},
        cell_data={
            "Normalized_flux_m_s": [np.column_stack((flux, np.zeros(len(tri))))]
        },
    )
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    change = 100 * (density - 1)
    limit = max(1e-8, abs(change).max())
    field = ax.tripcolor(
        *points.T,
        tri,
        change,
        shading="gouraud",
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
    )
    ax.set(
        aspect="equal",
        xlabel="x (µm)",
        ylabel="z (µm)",
        title="Copper density change from initial state",
    )
    fig.colorbar(field, ax=ax, label="Change (%)")
    fig.savefig(folder / "transport.png", dpi=160)
    plt.close(fig)
