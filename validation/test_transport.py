"""Blocking boundary benchmarks on a one-micron square."""

import unittest, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from transport import integrate
from config import Physics, Config


def square(n):
    p = np.array([(x / n, y / n) for y in range(n + 1) for x in range(n + 1)])
    a = np.array([y * (n + 1) + x for y in range(n) for x in range(n)])
    b = a + n + 1
    return p, np.vstack((np.c_[a, a + 1, b], np.c_[b, b + 1, a + 1]))


class Transport(unittest.TestCase):
    def test_diffusion(self):
        errors = []
        for n, steps in [(8, 10), (16, 40), (32, 160)]:
            p, t = square(n)
            mode = 0.2 * np.cos(np.pi * p[:, 0])
            final, _, _, _ = integrate(
                p, t, 1, 1e-12, np.zeros((len(t), 2)), 0.1, steps, 1 + mode
            )
            exact = 1 + mode * np.exp(-0.1 * np.pi**2)
            errors.append(np.sqrt(np.mean((final - exact) ** 2)))
        self.assertLess(errors[-1], 0.0005)
        self.assertLess(errors[-1], errors[0] / 6)

    def test_drift(self):
        p, t = square(24)
        for sign in (-1, 0, 1):
            vel = np.tile([sign * 1e-6, 0], (len(t), 1))
            final, flux, history, _ = integrate(
                p, t, 1, 1e-12, vel, 4, 40, np.ones(len(p))
            )
            exact = np.exp(sign * p[:, 0])
            if sign:
                exact *= sign / np.expm1(sign)
            np.testing.assert_allclose(final, exact, atol=0.002)
            self.assertLess(history[-1]["mass_error"], 1e-10)
            if not sign:
                np.testing.assert_allclose(flux, 0, atol=1e-15)

    def test_via(self):
        from tempfile import TemporaryDirectory
        from dataclasses import replace
        from mesh import generate
        import electrical, transport

        c = Config(size=0.8, radius=1.3)
        with TemporaryDirectory() as folder:
            xy, cu, _ = generate(c, Path(folder) / "mesh.msh")
        sol = electrical.solve(c, xy, cu, "scipy")

        def run(**changes):
            return transport.solve(replace(c, **changes), sol, cu, None, True)[0]

        a = run()
        b = run(charge=-c.charge)
        self.assertAlmostEqual(sol[0][a.argmin(), 0], c.length)
        self.assertAlmostEqual(sol[0][b.argmin(), 0], 0)
        np.testing.assert_allclose(run(charge=0), 1, atol=1e-10, rtol=0)
        fine = run(steps=40)
        finer = run(steps=80)
        self.assertLess(np.max(abs(finer - fine)), np.max(abs(fine - a)))

    def test_guards(self):
        with self.assertRaises(ValueError):
            Physics(electromigration=True).check()
        with self.assertRaises(ValueError):
            Config(steps=0).check()
        p, t = square(2)
        with self.assertRaises(ValueError):
            integrate(
                p, t, 1, 1e-12, np.ones((len(t), 2)) * 1e-4, 1, 1, np.ones(len(p))
            )


if __name__ == "__main__":
    unittest.main()
