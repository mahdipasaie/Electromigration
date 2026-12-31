"""Steady heat diffusion, perfect interfaces, prescribed sink and insulated remainder."""

import numpy as np
from runlog import finite
from scipy.sparse.linalg import spsolve
from fem import assemble
from materials import UM


def diffusion(xy, cells, depth, k, q, fixed):
    """Return rise above a common sink [K] and heat balance. k in W/m/K, q in W/m³."""
    if not fixed.any() or fixed.all():
        raise ValueError("Need sink and free nodes")
    K, _, area = assemble(xy, cells, depth, np.broadcast_to(k, len(cells)))
    watts = area * depth * UM * q
    load = np.bincount(
        cells.ravel(), weights=np.repeat(watts / 3, 3), minlength=len(xy)
    )
    rise = np.zeros(len(xy))
    free = ~fixed
    rise[free] = spsolve(K[free][:, free], load[free])
    finite("temperature rise", rise)
    residual = K @ rise - load
    removed = -residual[fixed].sum()
    total = watts.sum()
    error = max(abs(removed - total), np.max(abs(residual[free]))) / max(
        abs(total), 1e-30
    )
    if not np.isfinite(rise).all() or not np.isfinite(error) or error > 1e-6:
        raise RuntimeError(f"Thermal balance failed: {error}")
    return rise, dict(
        heat_in_W=float(total), heat_out_W=float(removed), thermal_error=float(error)
    )


def solve(c, xy, cu, gap, source, power_uW):
    # Copper cell order is preserved when electrical nodes are compacted.
    cells = np.vstack((cu, gap))
    k = np.where(np.arange(len(cells)) < len(cu), c.k_cu, c.k_gap)
    q = np.concatenate((source, np.zeros(len(gap))))
    fixed = abs(xy[:, 1] + c.rail) < 1e-8
    rise, stats = diffusion(xy, cells, c.depth, k, q, fixed)
    if not np.isclose(stats["heat_in_W"] * 1e6, power_uW, rtol=1e-8, atol=0):
        raise RuntimeError("Electrical and thermal source powers disagree")
    if c.sink + rise.min() <= 0:
        raise ValueError("Nonpositive absolute temperature. Check thermal inputs.")
    stats["min_K"] = float(c.sink + rise.min())
    peak = rise.argmax()
    stats.update(
        peak_rise_K=float(rise[peak]),
        peak_K=float(c.sink + rise[peak]),
        hotspot_um=xy[peak].tolist(),
    )
    return cells, rise, q, stats
