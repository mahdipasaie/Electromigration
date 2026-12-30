"""Serial P1 conduction. Unit potential drop followed by fixed-current scaling."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from materials import UM, SIGMA

def fenics_solution(x, cells, inlet, outlet):
    from mpi4py import MPI
    import basix.ufl
    import ufl
    from dolfinx import fem, mesh
    from dolfinx.fem.petsc import LinearProblem
    import inspect
    coord = basix.ufl.element("Lagrange","triangle",1,shape=(2,))
    domain = mesh.create_mesh(MPI.COMM_SELF,cells.astype(np.int64),
                              np.ascontiguousarray(x),ufl.Mesh(coord))
    V = fem.functionspace(domain, ("Lagrange",1))
    # Map reordered P1 dofs back to the Gmsh vertex order.
    from scipy.spatial import cKDTree
    dist, idx = cKDTree(x).query(V.tabulate_dof_coordinates()[:,:2])
    if max(dist)>1e-9 or len(np.unique(idx))!=len(x):
        raise RuntimeError("Could not map all P1 vertices")
    bcs = [fem.dirichletbc(fem.Constant(domain,float(value)),
                            np.flatnonzero(mask[idx]).astype(np.int32),V)
           for mask,value in [(inlet,1),(outlet,0)]]
    u,v = ufl.TrialFunction(V),ufl.TestFunction(V)
    a = ufl.inner(ufl.grad(u),ufl.grad(v))*ufl.dx
    rhs = ufl.inner(fem.Constant(domain,0.),v)*ufl.dx
    extra = {}
    if 'petsc_options_prefix' in inspect.signature(LinearProblem).parameters:
        extra['petsc_options_prefix']='via_'
    problem = LinearProblem(a,rhs,bcs=bcs,petsc_options={
        'ksp_type':'preonly','pc_type':'lu'},**extra)
    result = np.empty(len(x))
    result[idx] = problem.solve().x.array.real
    return result

def solve(c, xy, cu, backend):
    used, inverse = np.unique(cu.ravel(),return_inverse=True)
    tri = inverse.reshape(-1,3)
    points = xy[used]
    p = points[tri]
    x,z = p[:,:,0],p[:,:,1]
    dx = np.roll(x,-1,axis=1)-np.roll(x,1,axis=1)
    dz = np.roll(z,-1,axis=1)-np.roll(z,1,axis=1)
    det = (x*dz).sum(axis=1)
    if np.any(abs(det)<1e-15):
        raise ValueError("Degenerate triangle")
    grad = np.stack((dz,-dx),axis=2)/det[:,None,None]
    area = abs(det)/2
    local = SIGMA*c.depth*UM*area[:,None,None]*(grad@grad.transpose(0,2,1))
    K = coo_matrix((local.ravel(),(tri.repeat(3,axis=1).ravel(),
                   np.tile(tri,(1,3)).ravel())),shape=(len(points),)*2).tocsr()
    X,Z = points.T
    inlet = (abs(X)<1e-8)&(Z>=c.height-1e-8)
    outlet = (abs(X-c.length)<1e-8)&(Z<=1e-8)
    free = ~(inlet|outlet)
    if backend=='fenicsx':
        v = fenics_solution(points,tri,inlet,outlet)
    else:
        v = inlet.astype(float)
        v[free] = spsolve(K[free][:,free],-(K@v)[free])
    # Reactions at equipotential contacts give conservative terminal currents.
    v *= c.current/(K@v)[inlet].sum()
    reactions = K@v
    j = -SIGMA*np.einsum('ni,nij->nj',v[tri],grad)/UM
    power = ((j*j).sum(axis=1)*area).sum()*c.depth*UM**3/SIGMA
    # Integrate downward current over each via, averaged along its height.
    cx,cz = p.mean(axis=1).T
    currents = []
    for centre in c.centres:
        inside = (abs(cx-centre)<c.width/2)&(cz>0)&(cz<c.height)
        currents.append(-np.dot(j[inside,1],area[inside])*c.depth*UM**2/c.height)
    drop = v[inlet].mean()
    errors = [abs(reactions[outlet].sum()+c.current)/c.current,
              abs(sum(currents)/c.current-1),abs(power/(drop*c.current)-1),
              max(abs(reactions[free]))/c.current]
    if not np.all(np.isfinite(errors)) or max(errors)>1e-6 or drop<=0:
        raise RuntimeError(f"Conservation failed: {errors}")
    stats = dict(resistance_mOhm=drop/c.current*1e3, voltage_mV=drop*1e3,
                 power_uW=power*1e6,left_percent=100*currents[0]/c.current,
                 right_percent=100*currents[1]/c.current,max_balance_error=max(errors))
    return points, tri, v, j, {k:float(val) for k,val in stats.items()}
