"""Independent weak balances on a small patch, plus run log regressions."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
import csv
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import Config, Physics
from main import run
import runlog
import electrical, thermal, mechanics, transport, electrothermal


class Audit(unittest.TestCase):
    def test_weak_balances(self):
        # Invert affine interpolation independently of the production gradients.
        xy = np.array([[0.0, 0.0], [2, 0], [2, 1], [0, 1], [0.7, 0.4]])
        tri = np.array([[0, 1, 4], [4, 2, 1], [2, 3, 4], [0, 3, 4]])
        x, z = xy.T
        basis = np.column_stack((np.ones(len(x)), xy * 1e-6))[tri]
        grad = np.linalg.inv(basis)[:, 1:, :]
        volume = abs(np.linalg.det(basis)) * 0.5 * 2e-6

        def derivative(field):
            return np.einsum("eij,ej...->ei...", grad, field[tri])

        def balance(terms):
            self.assertLess(abs(terms.sum()), max(abs(terms).sum(), 1e-30) * 1e-10)

        rng = np.random.default_rng(7)
        test = rng.normal(size=len(x))
        sigma = np.array([3.0, 4.0, 5.0, 6.0]) * 1e7
        V, j, _, _ = electrical.conduction(
            xy, tri, x == 0, x == 2, 0.01, 2, "scipy", sigma=sigma
        )
        np.testing.assert_allclose(
            j, -sigma[:, None] * derivative(V), rtol=1e-11, atol=1e-5
        )
        w = test * (x > 0) * (x < 2)
        balance(volume * (derivative(w) * j).sum(axis=1))
        q = np.sum(j * j, axis=1) / sigma
        k = np.array([400.0, 1.4, 400.0, 1.4])
        T, _ = thermal.diffusion(xy, tri, 2, k, q, z == 0)
        w = test * (z != 0)
        balance(
            volume
            * (
                k * (derivative(T) * derivative(w)).sum(axis=1)
                - q * w[tri].mean(axis=1)
            )
        )
        fixed = np.column_stack(((x == 0) & (z == 0), z == 0))
        u, s, _ = mechanics.elasticity(
            xy, tri, 2, 120e9, 0.34, T[tri].mean(axis=1) * 17e-6, fixed
        )
        virtual = rng.normal(size=u.shape)
        virtual[fixed] = 0
        G = derivative(virtual)
        balance(
            volume
            * (
                G[:, 0, 0] * s["xx_Pa"]
                + G[:, 1, 1] * s["zz_Pa"]
                + (G[:, 0, 1] + G[:, 1, 0]) * s["xz_Pa"]
            )
        )
        initial = np.linspace(0.95, 1.05, len(x))
        velocity = rng.normal(size=(4, 2)) * 1e-10
        final, flux, _, _ = transport.integrate(
            xy, tri, 2, 1e-15, velocity, 10, 1, initial
        )
        np.testing.assert_allclose(
            flux,
            -1e-15 * derivative(final)
            + velocity * final[tri].mean(axis=1, keepdims=True),
            atol=1e-22,
        )
        rate = ((final - initial) * test)[tri].mean(axis=1) / 10
        balance(volume * (rate - (derivative(test) * flux).sum(axis=1)))

    def test_resolution(self):
        xy = np.array([[0.0, 0.0], [3, 0], [0, 4]])
        tri = np.array([[0, 1, 2]])
        messages = []
        runlog.mesh_checks(messages.append, xy, tri, np.empty((0, 3), dtype=int))
        self.assertFalse(any("WARN" in x for x in messages))
        xy[2, 1] = 0.001
        runlog.mesh_checks(messages.append, xy, tri, np.empty((0, 3), dtype=int))
        self.assertIn("Thin triangle", messages[-1])
        xy[2, 1] = 4
        args = (xy, tri, 1, 1e-12, np.array([[1e-7, 0]]), 10, 1, np.ones(3))
        metrics = {}
        before = transport.integrate(*args)
        after = transport.integrate(*args, diagnostics=metrics.update)
        np.testing.assert_array_equal(before[0], after[0])
        self.assertAlmostEqual(metrics["min_altitude_um"], 2.4)
        self.assertAlmostEqual(metrics["max_fourier"], 10 / 2.4**2)
        self.assertAlmostEqual(metrics["max_courant"], 1 / 2.4)
        self.assertGreaterEqual(metrics["condition_1_estimate"], 1)
        runlog.time_checks(
            messages.append,
            Config(duration=10, steps=1),
            Physics(diffusion=True),
            metrics,
        )
        self.assertIn("--steps 2", messages[-1])

    def test_bad_step(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            xy = np.array([[0.0, 0.0], [1, 0], [0, 1]])
            tri = np.array([[0, 1, 2]])
            with self.assertRaises(FloatingPointError), runlog.run_log(folder):
                with patch("transport.splu") as lu:
                    lu.return_value.solve.side_effect = [
                        np.ones(3),
                        np.array([1.0, np.nan, 1.0]),
                    ]
                    transport.integrate(
                        xy, tri, 1, 1e-16, np.zeros((1, 2)), 20, 2, np.ones(3)
                    )
            text = (folder / "log.txt").read_text()
            self.assertIn("[CRITICAL] [TRANSPORT] FAILED step 2", text)
            self.assertIn("relative density(1,)", text)
            self.assertEqual(len((folder / "history.csv").read_text().splitlines()), 2)
            self.assertNotIn("COMPLETE", text)

    def test_interruption(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            with self.assertRaises(KeyboardInterrupt), runlog.run_log(folder):
                runlog.timestep(
                    1, 2, dict(time_s=1, minimum=1, maximum=1, mass_error=0)
                )
                raise KeyboardInterrupt()
            self.assertEqual(len((folder / "history.csv").read_text().splitlines()), 2)
            self.assertIn("KeyboardInterrupt", (folder / "log.txt").read_text())

    def test_logs(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            p = Physics(
                thermal=True, feedback=True, diffusion=True, electromigration=True
            )
            for steps in (1, 40):
                root = Path(tmp) / str(steps)
                if steps == 1:
                    with self.assertRaises(electrothermal.ConvergenceError):
                        run(Config(size=1, iterations=steps), physics=p, output=root)
                else:
                    run(Config(size=1), physics=p, output=root)
                text = next(root.glob("*/log.txt")).read_text()
                self.assertEqual("COMPLETE" in text, steps > 1)
                self.assertEqual("FAILED" in text, steps == 1)
                self.assertIn("residual", text)
                if steps > 1:
                    self.assertIn("mass error", text)
                    self.assertIn("estimated condition", text)
                    with next(root.glob("*/history.csv")).open() as f:
                        self.assertEqual(len(list(csv.DictReader(f))), 20)
                    self.assertEqual(text.count("] Step "), 10)
                self.assertTrue(next(root.glob("*/feedback.csv")).is_file())


if __name__ == "__main__":
    unittest.main()
