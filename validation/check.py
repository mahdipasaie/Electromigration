"""Mesh refinement, symmetry, defect and optional backend checks."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from config import Config
from mesh import generate
from electrical import solve

with TemporaryDirectory() as path:
    print("radius_um size_um triangles R_mOhm left_percent residual")
    for radius in (0.,1.3):
        values=[]
        for size in (.62,.42,.30):
            c=Config(radius=radius,size=size)
            xy,t,g=generate(c,Path(path)/'check.msh')
            v=solve(c,xy,t,'scipy')
            if '--fenicsx' in sys.argv:
                other=solve(c,xy,t,'fenicsx')
                np.testing.assert_allclose(v[2],other[2],rtol=1e-6,atol=1e-11)
            s=v[-1]
            share=s['left_percent']
            assert (abs(share-50)<.1 if not radius else share<49)
            values.append(s['resistance_mOhm'])
            print(radius,size,len(t)+len(g),round(values[-1],6),round(share,5),s['max_balance_error'])
        assert abs(values[-1]/values[-2]-1)<.01
        if not radius:
            base=values[-1]
        else:
            assert values[-1]>base
    print("PASS")
