import numpy as np
from scipy.sparse import coo_matrix
from materials import UM


def gradients(points, tri):
    p = points[tri] * UM
    x, z = p[:, :, 0], p[:, :, 1]
    dx = np.roll(x, -1, axis=1) - np.roll(x, 1, axis=1)
    dz = np.roll(z, -1, axis=1) - np.roll(z, 1, axis=1)
    det = (x * dz).sum(axis=1)
    if np.any(abs(det) < 1e-28):
        raise ValueError("Degenerate triangle")
    grad = np.stack((dz, -dx), axis=2) / det[:, None, None]
    area = abs(det) / 2
    return grad, area


def assemble(points, tri, depth, coefficient):
    """P1 diffusion matrix for coordinates and thickness in micrometres."""
    grad, area = gradients(points, tri)
    local = (
        np.asarray(coefficient)[..., None, None]
        * depth
        * UM
        * area[:, None, None]
        * (grad @ grad.transpose(0, 2, 1))
    )
    K = coo_matrix(
        (local.ravel(), (tri.repeat(3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel())),
        shape=(len(points),) * 2,
    ).tocsr()
    return K, grad, area
