"""Mesh refinement, symmetry, defect and optional backend checks."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from dataclasses import replace

from config import Config
from electrical import conduction, solve
from materials import SIGMA
from mesh import generate


def bar(backend):
    # Analytic R = length / (conductivity * width * depth). Include both windings.
    points = np.array([[0, 0], [6, 0], [6, 2], [0, 2], [2, 1]], float)
    cells = np.array([[0, 1, 4], [4, 2, 1], [2, 3, 4], [3, 0, 4]])
    x = points[:, 0]
    I = 0.012
    R = 6e-6 / (SIGMA * 2e-6 * 3e-6)
    v, j, area, stats = conduction(points, cells, x == 0, x == 6, I, 3, backend)
    eq = np.testing.assert_allclose
    eq(area.sum(), 12e-12, atol=0, rtol=1e-12)
    eq(stats["resistance_mOhm"], R * 1000, rtol=1e-9)
    eq(stats["power_uW"], I**2 * R * 1e6, rtol=1e-9)
    eq(v, I * R * (1 - x / 6), atol=1e-13)
    eq(j[:, 0], I / 6e-12, rtol=1e-9)
    eq(j[:, 1], 0, atol=1e-4)
    print(backend, "analytic bar passed")


bar("scipy")
if "--fenicsx" in sys.argv:
    bar("fenicsx")


with TemporaryDirectory() as path:
    print("radius_um size_um triangles R_mOhm left_percent residual")
    for radius in (0.0, 1.3):
        values = []
        for size in (0.62, 0.42, 0.30):
            c = Config(radius=radius, size=size)
            xy, t, g = generate(c, Path(path) / "check.msh")
            v = solve(c, xy, t, "scipy")
            if "--fenicsx" in sys.argv:
                other = solve(c, xy, t, "fenicsx")
                np.testing.assert_allclose(v[2], other[2], rtol=1e-6, atol=1e-11)
            if size == 0.42:

                def area_um2(group, xy=xy):
                    a, b, d = xy[group].transpose(1, 0, 2)
                    return (
                        abs(np.linalg.det(np.stack((b - a, d - a), axis=1))).sum() / 2
                    )

                eq = np.testing.assert_allclose
                eq(area_um2(g), c.height * (c.length - 2 * c.width), rtol=1e-9)
                expected = 2 * (c.length * c.rail + c.width * c.height)
                eq(expected - area_um2(t), np.pi * radius**2, rtol=0.005, atol=1e-9)
                twice = solve(replace(c, current=c.current * 2), xy, t, "scipy")
                deep = solve(replace(c, depth=c.depth * 2), xy, t, "scipy")
                eq(twice[2], 2 * v[2], atol=1e-12)
                eq(twice[-1]["power_uW"], 4 * v[-1]["power_uW"])
                eq(deep[2], v[2] / 2, atol=1e-12)
                eq(deep[-1]["resistance_mOhm"], v[-1]["resistance_mOhm"] / 2)
            s = v[-1]
            share = s["left_percent"]
            assert abs(share - 50) < 0.1 if not radius else share < 49
            values.append(s["resistance_mOhm"])
            print(
                radius,
                size,
                len(t) + len(g),
                round(values[-1], 6),
                round(share, 5),
                s["max_balance_error"],
            )
        assert abs(values[-1] / values[-2] - 1) < 0.01
        if not radius:
            base = values[-1]
        else:
            assert values[-1] > base
    print("PASS")
