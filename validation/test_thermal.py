"""Isolated heat benchmarks and electrothermal regressions."""

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from dataclasses import replace
import numpy as np
import meshio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import Config, Physics
from thermal import diffusion, solve
from electrical import solve as dc
from materials import SIGMA
from mesh import generate
from main import run


class Heat(unittest.TestCase):
    def test_slab(self):
        # One-micron square, bottom sink, insulated top and sides.
        errors = []
        for n in (8, 16, 32):
            xy = np.array([(x / n, y / n) for y in range(n + 1) for x in range(n + 1)])
            a = np.array([y * (n + 1) + x for y in range(n) for x in range(n)])
            b = a + n + 1
            cells = np.vstack((np.c_[a, a + 1, b], np.c_[b, b + 1, a + 1]))
            z = xy[:, 1]
            for q in (0, 2e12):
                rise, s = diffusion(xy, cells, 3, 2, q, z == 0)
                exact = q * 1e-12 / 2 * (z - z * z / 2)
                self.assertAlmostEqual(s["heat_out_W"], q * 3e-18, places=14)
                if q:
                    errors.append(max(abs(rise - exact)))
                else:
                    np.testing.assert_array_equal(rise, 0)
        self.assertLess(errors[-1], 0.002)
        self.assertLess(errors[-1], errors[0] / 8)

    def test_interface(self):
        # Two layers, unit thickness each. Symmetric cells about the centreline.
        # Top layer generates 1e12 W/m³. Flux through lower layer is 1e6 W/m².
        xy = np.array(
            [[0, 0], [1, 0], [0, 1], [1, 1], [0, 2], [1, 2], [0.5, 0.5], [0.5, 1.5]]
        )
        cells = np.array(
            [
                [i, j, m]
                for a, m in [(0, 6), (2, 7)]
                for i, j in [(a, a + 1), (a + 1, a + 3), (a + 3, a + 2), (a + 2, a)]
            ]
        )
        k = np.repeat([2.0, 4.0], 4)
        q = np.repeat([0.0, 1e12], 4)
        rise, _ = diffusion(xy, cells, 1, k, q, xy[:, 1] == 0)
        np.testing.assert_allclose(rise[2:6], [0.5, 0.5, 0.625, 0.625], atol=1e-12)

    def test_dependencies(self):
        for p in (Physics(False, True), Physics(True, False, True)):
            with self.assertRaises(ValueError):
                p.check()

    def test_coupling(self):
        with TemporaryDirectory() as tmp:
            for radius in (0, 1.3):
                peaks = []
                for size in (0.62, 0.42, 0.30):
                    c = Config(radius=radius, size=size)
                    xy, cu, gap = generate(c, Path(tmp) / "test.msh")

                    def coupled(case):
                        *_, j, s = dc(case, xy, cu, "scipy")
                        _, rise, q, t = solve(
                            case,
                            xy,
                            cu,
                            gap,
                            (j * j).sum(axis=1) / SIGMA,
                            s["power_uW"],
                        )
                        np.testing.assert_array_equal(q[len(cu) :], 0)
                        np.testing.assert_array_equal(
                            rise[abs(xy[:, 1] + c.rail) < 1e-8], 0
                        )
                        self.assertGreater(rise.max(), 0)
                        self.assertGreaterEqual(rise.min(), -1e-10)
                        np.testing.assert_allclose(
                            t["heat_out_W"],
                            case.current * s["voltage_mV"] / 1000,
                            rtol=1e-7,
                        )
                        return rise

                    rise = coupled(c)
                    peaks.append(rise.max())
                    if size == 0.42:
                        np.testing.assert_allclose(
                            coupled(replace(c, current=2 * c.current)),
                            4 * rise,
                            atol=1e-12,
                        )
                print("radius", radius, "peak rise K", peaks)
                self.assertLess(abs(peaks[-1] / peaks[-2] - 1), 0.01)

    def test_switches(self):
        with TemporaryDirectory() as tmp:
            c = Config(size=1)
            results = []
            for p in (
                Physics(False, False),
                Physics(True, False),
                Physics(),
                Physics(thermal=True),
            ):
                root = Path(tmp) / str(p)
                s = run(c, output=root, physics=p)
                folder = next(root.iterdir())
                self.assertEqual((folder / "thermal.vtu").exists(), p.thermal)
                self.assertEqual((folder / "copper.vtu").exists(), p.electrical)
                self.assertEqual("power_uW" in s, p.joule)
                if p.electrical:
                    data = meshio.read(folder / "copper.vtu")
                    self.assertEqual("Joule_W_per_m3" in data.cell_data, p.joule)
                    results.append(data.point_data["Voltage_V"])
            for v in results[1:]:
                np.testing.assert_array_equal(v, results[0])


if __name__ == "__main__":
    unittest.main()
