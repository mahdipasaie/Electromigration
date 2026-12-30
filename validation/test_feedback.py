"""Run with --fenicsx to compare both electrical backends."""

import sys
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import Config, Physics
from materials import SIGMA
from mesh import generate
from electrothermal import solve, ConvergenceError

compare = "--fenicsx" in sys.argv
if compare:
    sys.argv.remove("--fenicsx")


class Feedback(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = Config(radius=1.3, size=1, current=0.2)
        with TemporaryDirectory() as tmp:
            cls.mesh = generate(cls.c, Path(tmp) / "feedback.msh")

    def case(self, feedback=True, backend="scipy", **kwargs):
        return solve(
            replace(self.c, **kwargs),
            Physics(thermal=True, feedback=feedback),
            *self.mesh,
            backend
        )

    def test_off_and_zero_alpha(self):
        off = self.case(False)
        zero = self.case(alpha=0)
        self.assertFalse(off[-1])
        for i in (1, 2, 3):
            np.testing.assert_allclose(zero[0][i], off[0][i], atol=1e-10)
        np.testing.assert_allclose(zero[2][1], off[2][1])

    def test_local_law_and_balance(self):
        sol, q, heat, sigma, history = self.case(sink=313.15)
        T = heat[1][self.mesh[1]].mean(axis=1) + 313.15
        np.testing.assert_allclose(SIGMA / sigma, 1 + 0.00393 * (T - 293.15), rtol=1e-9)
        np.testing.assert_allclose(q, (sol[3] ** 2).sum(axis=1) / sigma)
        self.assertLessEqual(history[-1]["residual_K"], self.c.tolerance)
        self.assertGreater(
            sol[-1]["resistance_mOhm"], self.case(False)[0][-1]["resistance_mOhm"]
        )
        self.assertAlmostEqual(
            heat[-1]["heat_out_W"],
            sol[-1]["voltage_mV"] * 0.001 * self.c.current,
            places=10,
        )
        np.testing.assert_allclose(
            heat[1], self.case(sink=313.15, relaxation=1)[2][1], atol=1e-8
        )

    def test_guards(self):
        with self.assertRaises(ValueError):
            Physics(feedback=True).check()
        with self.assertRaises(ValueError):
            self.case(relaxation=0)
        with self.assertRaises(ConvergenceError):
            self.case(sink=1)
        with self.assertRaises(ConvergenceError) as failure:
            self.case(iterations=2, relaxation=1e-12)
        self.assertEqual(len(failure.exception.history), 2)

    @unittest.skipUnless(compare, "pass --fenicsx")
    def test_backends(self):
        a = self.case()
        b = self.case(backend="fenicsx")
        np.testing.assert_allclose(a[0][2], b[0][2], rtol=1e-7, atol=1e-12)
        np.testing.assert_allclose(a[2][1], b[2][1], atol=1e-8)


if __name__ == "__main__":
    unittest.main()
