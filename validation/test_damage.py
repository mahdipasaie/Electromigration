"""Drift signs, pulse averaging, damage evolution and resistance thresholds."""

from dataclasses import replace
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from scipy.constants import elementary_charge, Boltzmann

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import Config, Physics
from damage import Porosity
from mesh import generate
from transport import drift_velocity, solve
import electrothermal


class Damage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = Config(size=1, radius=1.3, steps=5)
        cls.p = Physics(thermal=True, diffusion=True, electromigration=True)
        with TemporaryDirectory() as tmp:
            cls.mesh = generate(cls.c, Path(tmp) / "test.msh")
        cls.sol, _, cls.heat, cls.sigma, _ = electrothermal.solve(
            cls.c, cls.p, *cls.mesh, "scipy"
        )

    def test_forces(self):
        c = self.c
        p = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
        t = np.array([[0, 1, 2], [0, 2, 3]])
        temp = 300 + p[:, 0]

        def drift(**kwargs):
            return drift_velocity(c, p, t, None, False, temp, **kwargs)

        tm = drift(thermo=True)
        expected = (
            -c.diffusivity
            * c.heat_transport
            * elementary_charge
            * 1e6
            / (Boltzmann * temp[t].mean(axis=1) ** 2)
        )
        np.testing.assert_allclose(tm[:, 0], expected, atol=0)
        np.testing.assert_array_equal(tm[:, 1], 0)
        np.testing.assert_array_equal(drift(hydro=np.ones(2) * 1e6), 0)
        stress = np.array([2e6, 0])
        sm = drift(hydro=stress)
        expected = (
            c.diffusivity * c.atomic_volume * 1e12 / (Boltzmann * temp[t].mean(axis=1))
        )
        np.testing.assert_allclose(sm[:, 0], expected, atol=0)
        np.testing.assert_allclose(sm[:, 1], -expected, atol=0)
        np.testing.assert_allclose(drift(hydro=stress, thermo=True), tm + sm, atol=0)

    def test_duty(self):
        sol, _, heat, _, _ = electrothermal.solve(
            replace(self.c, duty=0.25), self.p, *self.mesh, "scipy"
        )
        np.testing.assert_allclose(sol[2], self.sol[2])
        np.testing.assert_allclose(heat[1], 4 * self.heat[1], atol=1e-12)

    def test_uniform_damage(self):
        c = replace(self.c, nucleation=0, growth_time=1000, failure_fraction=0.05)
        model = Porosity(c, *self.mesh[:2], self.sol, self.sigma, True)
        density = np.full(len(self.sol[0]), 0.9)
        model(density, dict(time_s=2000))
        expected = 0.1 * (1 - np.exp(-2))
        np.testing.assert_allclose(model.fraction, expected)
        self.assertAlmostEqual(
            model.records[0]["resistance_change"], 1 / (1 - expected) - 1
        )
        self.assertEqual(model.crossing, 2000)
        model(np.ones_like(density), dict(time_s=4000))
        np.testing.assert_allclose(model.fraction, expected)
        self.assertEqual(model.crossing, 2000)

    def test_transport(self):
        model = Porosity(self.c, *self.mesh[:2], self.sol, self.sigma, True)
        _, _, stats = solve(
            self.c, self.sol, self.mesh[1], self.heat[1], True, observer=model
        )
        self.assertIsNone(model.crossing)
        self.assertGreater(model.fraction.max(), 0)
        self.assertLess(stats["transport_mass_error"], 1e-10)
        self.assertTrue(
            np.all(np.diff([r["void_volume_um3"] for r in model.records]) >= 0)
        )
        self.assertGreater(model.records[-1]["resistance_change"], 0)

    def test_guards(self):
        for key in ("stress_migration", "thermomigration", "voids", "failure"):
            with self.assertRaises(ValueError):
                Physics(**{key: True}).check()
        with self.assertRaises(ValueError):
            Config(duty=0).check()


if __name__ == "__main__":
    unittest.main()
