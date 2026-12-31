"""Small-strain isotropic plane strain in x,z. Tension is positive."""

import numpy as np
from runlog import finite, stiffness
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from fem import gradients
from materials import UM


def elasticity(xy, cells, depth, young, nu, eigenstrain, fixed):
    """Linear triangles. Eigenstrain is the isotropic free strain per element."""
    grad, area = gradients(xy, cells)
    n = len(cells)
    volume = area * depth * UM
    lam = young * nu / ((1 + nu) * (1 - 2 * nu))
    mu = young / (2 * (1 + nu))
    # Engineering shear strain gamma_xz. Out-of-plane strain yy is zero.
    B = np.zeros((n, 3, 6))
    B[:, 0, ::2] = B[:, 2, 1::2] = grad[:, :, 0]
    B[:, 1, 1::2] = B[:, 2, ::2] = grad[:, :, 1]
    C = np.zeros((n, 3, 3))
    C[:, 0, 0] = C[:, 1, 1] = lam + 2 * mu
    C[:, 0, 1] = C[:, 1, 0] = lam
    C[:, 2, 2] = mu
    thermal = (3 * lam + 2 * mu) * eigenstrain
    Bt = B.transpose(0, 2, 1) * volume[:, None, None]
    local = Bt @ C @ B
    dofs = (2 * cells[:, :, None] + np.arange(2)).reshape(n, 6)
    K = coo_matrix(
        (
            local.ravel(),
            (dofs.repeat(6, axis=1).ravel(), np.tile(dofs, (1, 6)).ravel()),
        ),
        shape=(xy.size, xy.size),
    ).tocsr()
    forces = (Bt[:, :, 0] + Bt[:, :, 1]) * np.asarray(thermal)[..., None]
    rhs = np.bincount(dofs.ravel(), weights=forces.ravel(), minlength=xy.size)
    free = ~fixed.ravel()
    u = np.zeros(xy.size)
    stiffness(K, free)
    if free.any() and rhs.any():
        u[free] = spsolve(K[free][:, free], rhs[free])
    finite("displacement", u.reshape(-1, 2))
    residual = K @ u - rhs
    err = np.max(abs(residual[free]), initial=0) / max(np.max(abs(rhs)), 1e-30)
    if not np.isfinite(err) or err > 1e-6:
        raise RuntimeError(f"Mechanical equilibrium failed: {err}")
    ex, ez, gamma = np.einsum("ijk,ik->ij", B, u[dofs]).T
    sy = lam * (ex + ez) - thermal
    sx, sz, tau = sy + 2 * mu * ex, sy + 2 * mu * ez, mu * gamma
    vm = np.sqrt(((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) / 2 + 3 * tau**2)
    fields = dict(
        xx_Pa=sx,
        zz_Pa=sz,
        yy_Pa=sy,
        xz_Pa=tau,
        hydrostatic_Pa=(sx + sy + sz) / 3,
        von_Mises_Pa=vm,
    )
    for name, field in fields.items():
        finite(name, field)
    return u.reshape(-1, 2), fields, float(err)


def solve(c, xy, cu, gap, rise=None):
    cells = np.vstack((cu, gap))
    copper = np.arange(len(cells)) < len(cu)

    def material(a, b):
        return np.where(copper, a, b)

    strain = np.zeros(len(cells))
    if rise is not None:
        strain = material(c.cte_cu, c.cte_gap) * (
            (c.sink - c.stress_free) + rise[cells].mean(axis=1)
        )
    fixed = np.zeros_like(xy, dtype=bool)
    fixed[:, 1] = abs(xy[:, 1] + c.rail) < 1e-8
    fixed[:, 0] = fixed[:, 1] & (abs(xy[:, 0]) < 1e-8)
    if fixed[:, 0].sum() != 1 or fixed[:, 1].sum() < 2:
        raise ValueError("Missing bottom support nodes")
    u, fields, error = elasticity(
        xy,
        cells,
        c.depth,
        material(c.young_cu, c.young_gap),
        material(c.nu_cu, c.nu_gap),
        strain,
        fixed,
    )
    vm = fields["von_Mises_Pa"][copper]
    hydro = fields["hydrostatic_Pa"][copper]
    stats = dict(
        mechanical_error=error,
        max_displacement_m=float(np.linalg.norm(u, axis=1).max()),
        cu_mean_vm_Pa=float(np.average(vm, weights=gradients(xy, cu)[1])),
        cu_max_vm_Pa=float(vm.max()),
        cu_min_hydro_Pa=float(hydro.min()),
        cu_max_hydro_Pa=float(hydro.max()),
        mechanical_bc="bottom z roller, lower left x fixed, other faces traction free",
        mechanical_backend="scipy",
    )
    fields.update(thermal_strain=strain, copper=copper.astype(np.int32))
    return cells, u, fields, stats
