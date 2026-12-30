"""Plane-strain benchmarks and coupled regressions."""

import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from dataclasses import replace
import numpy as np
import meshio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import mechanics
import electrothermal
from mesh import generate
from config import Config, Physics
from main import run


class Mechanical(unittest.TestCase):
    def test_uniform(self):
        xy = np.array([[0, 0], [2, 0], [2, 1], [0, 1], [0.8, 0.6]], float)
        tri = np.array([[0, 1, 4], [4, 2, 1], [2, 3, 4], [0, 3, 4]])
        E, nu, e = 100e9, 0.3, 1e-4
        fixed = np.ones_like(xy, bool)
        u, s, _ = mechanics.elasticity(xy, tri, 1, E, nu, e, fixed)
        np.testing.assert_allclose(s["hydrostatic_Pa"], -E * e / (1 - 2 * nu))
        np.testing.assert_array_equal(s["von_Mises_Pa"], 0)
        fixed[:, 1] = xy[:, 1] == 0
        fixed[:, 0] = False
        fixed[0, 0] = True
        u, s, _ = mechanics.elasticity(xy, tri, 1, E, nu, e, fixed)
        np.testing.assert_allclose(u, xy * 1e-6 * (1 + nu) * e, atol=1e-22)
        for k in ("xx_Pa", "zz_Pa", "xz_Pa"):
            np.testing.assert_allclose(s[k], 0, atol=1e-6)
        np.testing.assert_allclose(s["yy_Pa"], -E * e)
        np.testing.assert_allclose(s["von_Mises_Pa"], E * e)
        np.testing.assert_allclose(s["hydrostatic_Pa"], -E * e / 3)

    def test_switches(self):
        for p in (
            Physics(expansion=True, thermal=True),
            Physics(mechanics=True, expansion=True),
        ):
            with self.assertRaises(ValueError):
                p.check()
        with self.assertRaises(ValueError):
            Config(nu_gap=0.5).check()
        with TemporaryDirectory() as tmp:
            c = Config(size=1, radius=1.3)
            base = Physics(thermal=True)
            outputs = []
            for i, p in enumerate(
                (
                    base,
                    replace(base, mechanics=True),
                    replace(base, mechanics=True, expansion=True),
                )
            ):
                root = Path(tmp) / str(i)
                s = run(c, output=root, physics=p)
                folder = next(root.iterdir())
                outputs.append((s["peak_K"], s["resistance_mOhm"]))
                self.assertEqual((folder / "mechanics.vtu").exists(), p.mechanics)
                if p.mechanics:
                    data = meshio.read(folder / "mechanics.vtu")
                    self.assertEqual(
                        data.cell_data["von_Mises_Pa"][0].max() > 0, p.expansion
                    )
                    self.assertIn("mechanics.png", (folder / "report.md").read_text())
            self.assertEqual(outputs[0], outputs[1])
            self.assertEqual(outputs[0], outputs[2])

    def test_mesh_and_scaling(self):
        with TemporaryDirectory() as tmp:
            for radius in (0, 1.3):
                values = []
                for size in (0.62, 0.42, 0.30):
                    c = Config(radius=radius, size=size)
                    mesh = generate(c, Path(tmp) / "test.msh")
                    rise = electrothermal.solve(
                        c, Physics(thermal=True), *mesh, "scipy"
                    )[2][1]
                    cells, u, fields, stats = mechanics.solve(c, *mesh, rise)
                    copper = mesh[1]
                    area = mechanics.gradients(mesh[0], copper)[1]
                    values.append(
                        np.average(fields["von_Mises_Pa"][: len(copper)], weights=area)
                    )
                    if size == 0.62:
                        _, u2, f2, _ = mechanics.solve(c, *mesh, 2 * rise)
                        np.testing.assert_allclose(u2, 2 * u)
                        np.testing.assert_allclose(
                            f2["hydrostatic_Pa"], 2 * fields["hydrostatic_Pa"]
                        )
                print(
                    "radius",
                    radius,
                    "area-average copper von Mises (Pa)",
                    values,
                    file=sys.stderr,
                )
                self.assertGreater(values[-1], 0)
                self.assertLess(abs(values[-1] / values[-2] - 1), 0.02)


if __name__ == "__main__":
    unittest.main()
