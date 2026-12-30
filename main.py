"""Generate one self-contained record per simulation."""

import argparse
import hashlib
import json
import platform
from dataclasses import asdict, fields
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from tempfile import mkdtemp

from config import Config
from electrical import solve
from materials import SIGMA
from mesh import generate
from postprocessing import export, picture

ROOT = Path(__file__).resolve().parent


def versions(backend):
    packages = ["numpy", "scipy", "matplotlib", "gmsh", "meshio"]
    if backend == "fenicsx":
        packages += ["fenics-dolfinx", "petsc4py", "mpi4py"]
    info = {"python": platform.python_version()}
    for package in packages:
        try:
            info[package] = version(package)
        except PackageNotFoundError:
            info[package] = "unavailable"
    return info


def record(folder, c, s):
    (folder / "summary.json").write_text(
        json.dumps(s, indent=2, allow_nan=False) + "\n"
    )
    text = f"""# Two parallel copper vias

{s["utc"]} · {s["backend"]} · {s["triangles"]:,} triangles · {s["nodes"]:,} nodes

The left via has a centred cavity of radius {c.radius:g} µm (zero means healthy).
Pitch is {c.pitch:g} µm. Both strips are {c.width:g} µm wide and {c.height:g} µm high,
with a uniform out-of-plane depth of {c.depth:g} µm.
"""
    if s["backend"] != "mesh":
        text += f"""
## DC results

A fixed {c.current * 1000:g} mA enters the top left and exits the bottom right.
All other copper boundaries are insulating. Conductivity is {SIGMA:g} S/m.

| Quantity | Result |
|---|---:|
| Left current | {s["left_percent"]:.4f}% |
| Right current | {s["right_percent"]:.4f}% |
| Resistance | {s["resistance_mOhm"]:.5f} mΩ |
| Potential drop | {s["voltage_mV"]:.6f} mV |
| Joule power | {s["power_uW"]:.6f} µW |

Current, power and residual checks passed. Maximum normalized error was {s["max_balance_error"]:.2e}
(limit 1e-6). This checks consistency only. It does not measure discretization error.
The model does not predict temperature, degradation or lifetime.
"""
    text += f"""
![Simulation output](preview.png)

## Reproduce from the project root

```sh
{s["command"]}
```

See [summary.json](summary.json) for input values, software versions and source fingerprint.
"""
    (folder / "report.md").write_text(text, encoding="utf-8")


def run(c, backend="scipy", mesh_only=False, output=None):
    c.check()
    mode = "mesh" if mesh_only else backend
    now = datetime.now(timezone.utc)
    root = Path(output) if output else ROOT / "results"
    root.mkdir(exist_ok=True, parents=True)
    name = f"{now:%Y%m%dT%H%M%SZ}_p{c.pitch:g}_r{c.radius:g}_{mode}_"
    folder = Path(mkdtemp(prefix=name, dir=root))
    print("Output:", folder)
    xy, cu, gap = generate(c, folder / "domain.msh")
    command = "python main.py " + (" ".join(f"--{k} {v}" for k, v in asdict(c).items()))
    command += " --mesh-only" if mesh_only else f" --backend {backend}"
    fingerprint = hashlib.sha256()
    for file in sorted(ROOT.glob("*.py")):
        fingerprint.update(file.name.encode() + b"\0" + file.read_bytes())
    s = {
        "utc": now.isoformat(),
        "backend": mode,
        "parameters": asdict(c),
        "units": "geometry in micrometres, current in amperes",
        "conductivity_S_m": SIGMA,
        "nodes": len(xy),
        "copper": len(cu),
        "dielectric": len(gap),
        "triangles": len(cu) + len(gap),
        "command": command,
        "versions": versions(mode),
        "source_sha256": fingerprint.hexdigest(),
    }
    sol = None
    if not mesh_only:
        sol = solve(c, xy, cu, backend)
        s.update(sol[-1])
        export(folder / "copper.vtu", sol)
    picture(folder / "preview.png", c, xy, cu, gap, sol)
    record(folder, c, s)
    print((folder / "report.md").read_text(encoding="utf-8").split("![")[0])
    return s


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description="2D via pair, fixed total current")
    for f in fields(Config):
        cli.add_argument(
            "--" + f.name,
            type=float,
            default=f.default,
            help=f"default {f.default} " + ("A" if f.name == "current" else "um"),
        )
    cli.add_argument("--mesh-only", action="store_true")
    cli.add_argument("--backend", choices=["fenicsx", "scipy"], default="scipy")
    args = vars(cli.parse_args())
    backend = args.pop("backend")
    mesh_only = args.pop("mesh_only")
    run(Config(**args), backend, mesh_only)
