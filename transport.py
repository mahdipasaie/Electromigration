"""Transient normalized copper density with blocking boundaries and fixed geometry."""

import numpy as np
import runlog
from scipy.constants import elementary_charge, Boltzmann
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu, LinearOperator, onenormest, norm
from fem import gradients
from materials import UM


def integrate(
    points,
    tri,
    depth,
    D,
    velocity,
    duration,
    steps,
    initial,
    observer=None,
    diagnostics=None,
):
    """Lumped P1 backward Euler. Velocity is elementwise in m/s."""
    grad, area = gradients(points, tri)
    volume = area * depth * UM
    weights = np.bincount(
        tri.ravel(), weights=np.repeat(volume / 3, 3), minlength=len(points)
    )
    edges = points[tri] - points[np.roll(tri, 1, axis=1)]
    pe = np.max(
        np.linalg.norm(edges, axis=2)
        * UM
        * np.linalg.norm(velocity, axis=1)[:, None]
        / D
    )
    if not np.isfinite(pe) or pe > 2:
        raise ValueError(
            f"Transport element Peclet number {pe:g} invalid or above 2. Refine the mesh."
        )
    # Weak form: -grad(test) dot flux, no boundary exchange even at electrodes.
    drift = np.einsum("nij,nj->ni", grad, velocity)
    local = volume[:, None, None] * (
        D * (grad @ grad.transpose(0, 2, 1)) - drift[:, :, None] / 3
    )
    A = coo_matrix(
        (local.ravel(), (tri.repeat(3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel())),
        shape=(len(points),) * 2,
    ).tocsc()
    dt = duration / steps
    system = (diags(weights) + dt * A).tocsc()
    factor = splu(system)
    if diagnostics is not None:
        # Reuse the sparse LU. Never form an inverse or a dense global matrix.
        inverse = LinearOperator(
            system.shape,
            matvec=factor.solve,
            rmatvec=lambda x: factor.solve(x, trans="T"),
            dtype=system.dtype,
        )
        # t=1 uses a deterministic start and a single vector at a time.
        cond = float(norm(system, 1) * onenormest(inverse, t=1))
        h = 2 * area / (UM * np.linalg.norm(edges, axis=2).max(axis=1))
        speed = np.linalg.norm(velocity, axis=1)
        rates = np.asarray(abs(A).sum(axis=1)).ravel() / weights
        diagnostics(
            dict(
                min_altitude_um=float(h.min() / UM),
                max_fourier=float(np.max(D * dt / h**2)),
                max_courant=float(np.max(speed * dt / h)),
                dt_rate_bound=float(dt * rates.max()),
                condition_1_estimate=cond,
            )
        )
    density = initial.copy()
    original = weights @ density
    history = []
    for i in range(1, steps + 1):
        runlog.stage("TRANSPORT", f"step {i}, t={i*dt:g} s")
        rhs = weights * density
        previous = density
        density = factor.solve(rhs)
        runlog.finite("relative density", density)
        residual = float(
            np.max(abs(system @ density - rhs)) / max(np.max(abs(rhs)), 1e-30)
        )
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError(f"Transport solve residual {residual:g} at step {i}")
        error = float(abs(weights @ density / original - 1))
        if not np.isfinite(density).all() or density.min() < 0 or error > 1e-8:
            raise RuntimeError(
                f"Transport step {i} at {i*dt:g} s: min C/C0={density.min():.4g}, mass error={error:.3g}. Check drift inputs and refine mesh and time steps."
            )
        history.append(
            dict(
                time_s=i * dt,
                max_depletion_rate_s=float(np.max(previous - density) / dt),
                mass_error=error,
                solve_residual=residual,
                minimum=float(density.min()),
                maximum=float(density.max()),
            )
        )
        if observer is not None:
            observer(density, history[-1])
        runlog.timestep(i, steps, history[-1])
    runlog.stage("TRANSPORT")
    flux = (
        -D * np.einsum("ni,nij->nj", density[tri], grad)
        + velocity * density[tri].mean(axis=1)[:, None]
    )
    runlog.finite("normalized flux", flux)
    return density, flux, history, float(pe)


def drift_velocity(c, points, tri, v, em, temperature, hydro=None, thermo=False):
    grad, area = gradients(points, tri)

    def gradient(nodal):
        return np.einsum("ni,nij->nj", nodal[tri], grad)

    temp = temperature[tri].mean(axis=1)[:, None]
    if np.any(temp <= 0):
        raise ValueError("Transport requires positive absolute temperature")
    force = np.zeros((len(tri), 2))
    if em:
        term = c.charge * elementary_charge * gradient(v)
        runlog.force("ELECTROMIGRATION", -term)
        force -= term
    if thermo:
        term = c.heat_transport * elementary_charge * gradient(temperature) / temp
        runlog.force("THERMOMIGRATION", -term)
        force -= term
    if hydro is not None:
        # Area-weighted recovery on copper only. Positive stress denotes tension.
        def lump(values):
            return np.bincount(tri.ravel(), weights=np.repeat(values, 3))

        recovered = lump(area * hydro) / lump(area)
        term = c.atomic_volume * gradient(recovered)
        runlog.force("STRESS MIGRATION", term)
        force += term
    runlog.stage("TRANSPORT")
    return c.diffusivity * force / (Boltzmann * temp)


def solve(
    c, sol, cu, rise, em, hydro=None, thermo=False, observer=None, diagnostics=None
):
    points, tri, v, _, _ = sol
    temperature = np.full(len(points), c.sink, dtype=float)
    if rise is not None:
        temperature += rise[np.unique(cu)]
    velocity = drift_velocity(c, points, tri, v, em, temperature, hydro, thermo)
    runlog.finite("drift velocity", velocity)
    density, flux, history, pe = integrate(
        points,
        tri,
        c.depth,
        c.diffusivity,
        velocity,
        c.duration,
        c.steps,
        np.ones(len(points)),
        observer,
        diagnostics,
    )
    stats = dict(
        max_drift_m_s=float(np.linalg.norm(velocity, axis=1).max()),
        max_flux_m_s=float(np.linalg.norm(flux, axis=1).max()),
        transport_history=history,
        transport_max_pe=pe,
        transport_residual=max(r["solve_residual"] for r in history),
        transport_mass_error=max(r["mass_error"] for r in history),
        min_relative_density=float(density.min()),
        max_relative_density=float(density.max()),
        transport_bc="all copper boundaries blocking",
    )
    if np.ptp(density) > 1e-10:
        stats["minimum_location_um"] = points[density.argmin()].tolist()
    for label, x in zip(("left", "right"), c.centres):
        inside = (
            (abs(points[:, 0] - x) <= c.width / 2 + 1e-8)
            & (points[:, 1] >= -1e-8)
            & (points[:, 1] <= c.height + 1e-8)
        )
        stats[label + "_min_relative_density"] = float(density[inside].min())
    return density, flux, stats
