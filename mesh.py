import gmsh
import numpy as np

from geometry import build


def generate(c, path):
    c.check()
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("ViaPair")
        build(c)
        mesh = gmsh.model.mesh
        gmsh.option.setNumber("Mesh.MeshSizeMax", c.size)
        gmsh.option.setNumber("Mesh.MinimumCirclePoints", 48)
        mesh.generate(2)
        gmsh.write(str(path))
        ids, xyz, _ = mesh.getNodes()
        xy = xyz.reshape(-1, 3)[:, :2].copy()
        lookup = np.zeros(int(ids.max()) + 1, dtype=int)
        lookup[ids] = np.arange(len(ids))
        groups = []
        for tag in (1, 2):
            blocks = [
                mesh.getElementsByType(2, int(s))[1]
                for s in gmsh.model.getEntitiesForPhysicalGroup(2, tag)
            ]
            groups.append(lookup[np.concatenate(blocks).reshape(-1, 3)])
        return xy, *groups
    finally:
        gmsh.finalize()
