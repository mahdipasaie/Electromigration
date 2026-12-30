"""A longitudinal section. X is horizontal, Z is drawn vertically."""

import gmsh


def build(c):
    model = gmsh.model
    occ = model.occ
    L, h, t, w = c.length, c.height, c.rail, c.width
    a, b = c.centres
    rails = [(2, occ.addRectangle(0, z, 0, L, t)) for z in (-t, h)]
    legs = [(2, occ.addRectangle(x - w / 2, 0, 0, w, h)) for x in (a, b)]
    if c.radius:
        hole = occ.addDisk(a, h / 2, 0, c.radius, c.radius)
        legs, _ = occ.cut(legs, [(2, hole)])
    gaps = [
        (2, occ.addRectangle(x, 0, 0, y - x, h))
        for x, y in [(0, a - w / 2), (a + w / 2, b - w / 2), (b + w / 2, L)]
    ]
    _, mapping = occ.fragment(rails + legs, gaps)
    occ.synchronize()
    for tag, name, regions in [
        (1, "Copper", mapping[:4]),
        (2, "Dielectric", mapping[4:]),
    ]:
        ids = [s for group in regions for dim, s in group if dim == 2]
        model.addPhysicalGroup(2, ids, tag)
        model.setPhysicalName(2, tag, name)
    for tag, name, x, z in [(11, "Inlet", 0, h + t / 2), (12, "Outlet", L, -t / 2)]:
        edges = [
            e
            for _, e in model.getEntities(1)
            if abs(occ.getCenterOfMass(1, e)[0] - x) < 1e-7
            and abs(occ.getCenterOfMass(1, e)[1] - z) < 1e-7
        ]
        if len(edges) != 1:
            raise RuntimeError("Unexpected terminal edges")
        model.addPhysicalGroup(1, edges, tag)
        model.setPhysicalName(1, tag, name)
    for p in model.getEntities(0):
        x, z, _ = model.getValue(0, p[1], [])
        size = c.size
        if 0 < z < h:
            size = min(size / 3, c.radius / 5, (w / 2 - c.radius) / 4)
        elif 0 < x < L:
            size /= 3
        model.mesh.setSize([p], size)
