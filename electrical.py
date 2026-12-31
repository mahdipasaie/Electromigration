"""Serial P1 conduction. Unit potential drop followed by fixed-current scaling."""

import numpy as np
from runlog import finite
from fem import assemble
from scipy.sparse.linalg import spsolve

from materials import SIGMA, UM


def fenics_solution(x, cells, inlet, outlet, sigma):
    import inspect

    import basix.ufl
    import ufl
    from dolfinx import fem, mesh
    from dolfinx.fem.petsc import LinearProblem
    from mpi4py import MPI

    coord = basix.ufl.element("Lagrange", "triangle", 1, shape=(2,))
    domain = mesh.create_mesh(
        comm=MPI.COMM_SELF,
        cells=cells.astype(np.int64),
        x=np.ascontiguousarray(x * UM),
        e=ufl.Mesh(coord),
    )
    V = fem.functionspace(domain, ("Lagrange", 1))
    # Map reordered P1 dofs back to the Gmsh vertex order.
    from scipy.spatial import cKDTree

    dist, idx = cKDTree(x * UM).query(V.tabulate_dof_coordinates()[:, :2])
    if max(dist) > 1e-15 or len(np.unique(idx)) != len(x):
        raise RuntimeError("Could not map all P1 vertices")
    bcs = [
        fem.dirichletbc(
            fem.Constant(domain, float(value)),
            np.flatnonzero(mask[idx]).astype(np.int32),
            V,
        )
        for mask, value in [(inlet, 1), (outlet, 0)]
    ]
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    integrand = ufl.inner(ufl.grad(u), ufl.grad(v))
    if np.ndim(sigma):
        # DG0 has one coefficient per cell. DOLFINx reorders imported cells.
        space = fem.functionspace(domain, ("DG", 0))
        weight = fem.Function(space)
        order = domain.topology.original_cell_index
        weight.x.array[space.dofmap.list.reshape(-1)] = sigma[order] / SIGMA
        integrand = weight * integrand
    a = integrand * ufl.dx
    rhs = ufl.inner(fem.Constant(domain, 0.0), v) * ufl.dx
    extra = {}
    if "petsc_options_prefix" in inspect.signature(LinearProblem).parameters:
        extra["petsc_options_prefix"] = "via_"
    problem = LinearProblem(
        a, rhs, bcs=bcs, petsc_options={"ksp_type": "preonly", "pc_type": "lu"}, **extra
    )
    result = np.empty(len(x))
    result[idx] = problem.solve().x.array.real
    return result


def solve(c, xy, cu, backend, joule=True, sigma=SIGMA):
    used, inverse = np.unique(cu.ravel(), return_inverse=True)
    tri = inverse.reshape(-1, 3)
    points = xy[used]
    X, Z = points.T
    inlet = (abs(X) < 1e-8) & (Z >= c.height - 1e-8)
    outlet = (abs(X - c.length) < 1e-8) & (Z <= 1e-8)
    v, j, area, stats = conduction(
        points, tri, inlet, outlet, c.current, c.depth, backend, joule, sigma
    )
    p = points[tri]
    # Integrate downward current over each via, averaged along its height.
    cx, cz = p.mean(axis=1).T
    currents = []
    for centre in c.centres:
        inside = (abs(cx - centre) < c.width / 2) & (cz > 0) & (cz < c.height)
        currents.append(-np.dot(j[inside, 1], area[inside]) * c.depth / c.height)
    err = abs(sum(currents) / c.current - 1)
    if not np.isfinite(err) or err > 1e-6:
        raise RuntimeError("Via current balance failed")
    stats.update(
        left_percent=100 * currents[0] / c.current,
        right_percent=100 * currents[1] / c.current,
        branch_error=err,
        max_balance_error=max(stats["max_balance_error"], err),
    )
    return points, tri, v, j, {k: float(val) for k, val in stats.items()}


def conduction(
    points, tri, inlet, outlet, current, depth, backend, joule=True, sigma=SIGMA
):
    """Cellwise conductor. Geometry in µm, current in A, voltage in V, J in A/m²."""
    if (
        backend not in ("scipy", "fenicsx")
        or not inlet.any()
        or not outlet.any()
        or (inlet & outlet).any()
    ):
        raise ValueError("Check solver and distinct, nonempty terminal masks")
    # Work in SI throughout assembly, field recovery and power integration.
    K, grad, area = assemble(points, tri, depth, sigma)
    free = ~(inlet | outlet)
    if backend == "fenicsx":
        v = fenics_solution(points, tri, inlet, outlet, sigma)
    else:
        v = inlet.astype(float)
        v[free] = spsolve(K[free][:, free], -(K @ v)[free])
    finite("unit voltage", v)
    # Reactions at equipotential contacts give conservative terminal currents.
    v *= current / (K @ v)[inlet].sum()
    reactions = K @ v
    j = -np.asarray(sigma)[..., None] * np.einsum("ni,nij->nj", v[tri], grad)
    finite("current density", j)
    drop = v[inlet].mean()
    errors = {
        "terminal_error": abs(reactions[outlet].sum() + current) / current,
        "interior_error": np.max(abs(reactions[free]), initial=0.0) / current,
    }
    if joule:
        power = (heat_source(j, sigma) * area).sum() * depth * UM
        errors["power_error"] = abs(power / (drop * current) - 1)
    if (
        not np.isfinite(list(errors.values())).all()
        or max(errors.values()) > 1e-6
        or drop <= 0
    ):
        raise RuntimeError(f"Conservation failed: {errors}")
    stats = dict(
        peak_J_A_m2=np.linalg.norm(j, axis=1).max(),
        resistance_mOhm=drop / current * 1e3,
        voltage_mV=drop * 1e3,
        max_balance_error=max(errors.values()),
        **errors,
    )
    if joule:
        stats["power_uW"] = power * 1e6
    return v, j, area, stats


def heat_source(j, sigma):
    q = (j * j).sum(axis=1) / sigma
    finite("Joule source", q)
    return q
