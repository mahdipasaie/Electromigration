import argparse
import json
from dataclasses import asdict
from pathlib import Path
from config import Config
from mesh import generate
from electrical import solve
from postprocessing import picture,export

ROOT = Path(__file__).resolve().parent

def run(c,backend='scipy',mesh_only=False):
    name = f'p{c.pitch:g}_r{c.radius:g}_h{c.size:g}_' + ('mesh' if mesh_only else backend)
    folder = ROOT/'results'/name
    folder.mkdir(exist_ok=True,parents=True)
    (ROOT/'plots').mkdir(exist_ok=True)
    xy,cu,gap = generate(c,folder/'domain.msh')
    summary = dict(parameters=asdict(c),nodes=len(xy),copper=len(cu),dielectric=len(gap),
                   triangles=len(cu)+len(gap))
    sol = None
    if not mesh_only:
        sol = solve(c,xy,cu,backend)
        summary.update(sol[-1])
        export(folder/'copper.vtu',sol)
    picture(ROOT/'plots'/(name+'.png'),c,xy,cu,gap,sol)
    report = json.dumps(summary,indent=2)
    (folder/'summary.json').write_text(report+'\n')
    print(name,report)
    return summary

if __name__=='__main__':
    cli=argparse.ArgumentParser(description='2D via pair, fixed total current')
    cli.add_argument('--pitch',type=float,default=Config.pitch,help='Centre spacing in um')
    cli.add_argument('--radius',type=float,default=Config.radius,help='Left cavity radius in um')
    cli.add_argument('--size',type=float,default=Config.size,help='Mesh spacing in um')
    cli.add_argument('--mesh-only',action='store_true')
    cli.add_argument('--backend',choices=['fenicsx','scipy'],default='scipy')
    args=cli.parse_args()
    run(Config(pitch=args.pitch,radius=args.radius,size=args.size),args.backend,args.mesh_only)
