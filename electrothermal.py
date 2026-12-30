"""One-way heating or relaxed fixed-point electrothermal feedback."""

import numpy as np
import electrical
import thermal
from materials import SIGMA

REFERENCE_K = 293.15


class ConvergenceError(RuntimeError):
    def __init__(self, message, history):
        super().__init__(message)
        self.history = history


def solve(c, physics, xy, cu, gap, backend):
    physics.check()
    c.check()
    if not physics.electrical:
        raise ValueError("Electrical physics required")
    history = []
    guess = np.zeros(len(xy))
    for step in range(c.iterations if physics.feedback else 1):
        sigma = SIGMA
        if physics.feedback:
            factor = 1 + c.alpha * ((c.sink - REFERENCE_K) + guess[cu].mean(axis=1))
            if not np.isfinite(factor).all() or np.any(factor <= 0):
                raise ConvergenceError("Invalid copper resistivity", history)
            sigma = SIGMA / factor
        sol = electrical.solve(c, xy, cu, backend, physics.joule, sigma)
        source = electrical.heat_source(sol[3], sigma) if physics.joule else None
        # Solve for cycle-average current. For rectangular pulses <I²>=<I>²/duty.
        if physics.joule and c.duty != 1:
            source /= c.duty
            sol[-1]["power_uW"] /= c.duty
        heat = None
        if physics.thermal:
            heat = thermal.solve(c, xy, cu, gap, source, sol[-1]["power_uW"])
        if not physics.feedback:
            return sol, source, heat, sigma, history
        delta = heat[1] - guess
        # Test the undamped residual. Small relaxation cannot fake convergence.
        residual = float(np.max(np.abs(delta)))
        history.append(
            dict(
                iteration=step + 1,
                residual_K=residual,
                peak_K=heat[-1]["peak_K"],
                power_uW=sol[-1]["power_uW"],
            )
        )
        if residual <= c.tolerance:
            return sol, source, heat, sigma, history
        guess += c.relaxation * delta
    raise ConvergenceError(
        f"Feedback failed after {c.iterations} iterations (residual {residual:g} K). Check loading and relaxation or use --no-feedback.",
        history,
    )
