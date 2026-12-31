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

from config import Config, Physics, TSV
import electrothermal
import mechanics
import transport
import runlog
from damage import Porosity
from postprocessing import concentration
from postprocessing import stress_maps
from postprocessing import temperature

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
    text += (
        "\nPreset "
        + s["preset"]
        + " · "
        + ", ".join(
            f"{key} {'on' if val else 'off'}" for key, val in s["physics"].items()
        )
        + "\n"
    )
    if s["physics"]["electrical"]:
        text += f"""
## DC results

A mean current of {c.current * 1000:g} mA enters the top left and exits the bottom right.
Duty fraction {c.duty:g}, on-current {c.current*1000/c.duty:g} mA. Fields are cycle averages.
All other copper boundaries are insulating. Reference conductivity is {SIGMA:g} S/m at 293.15 K.

| Quantity | Result |
|---|---:|
| Left current | {s["left_percent"]:.4f}% |
| Right current | {s["right_percent"]:.4f}% |
| Resistance | {s["resistance_mOhm"]:.5f} mΩ |
| Potential drop | {s["voltage_mV"]:.6f} mV |
"""
        if "power_uW" in s:
            text += f'| Joule power | {s["power_uW"]:.6f} µW |\n'
        text += f"""

Enabled electrical checks passed. Maximum normalized error was {s["max_balance_error"]:.2e}
(limit 1e-6). This checks consistency only. It does not measure discretization error.
Initial geometry. No calibrated lifetime prediction.
"""
    if s.get("feedback_history"):
        text += f"""
## Temperature feedback

Linear copper resistivity with α = {c.alpha:g} K⁻¹. Conductivity spans
{s['sigma_min']:.9g} to {s['sigma_max']:.9g} S/m.
Converged in {len(s['feedback_history'])} iterations with relaxation {c.relaxation:g}.
Maximum undamped temperature residual {s['feedback_history'][-1]['residual_K']:.3g} K
(tolerance {c.tolerance:g} K). See [feedback.csv](feedback.csv) for the iteration history.
"""
    if "peak_K" in s:
        text += f"""
## Steady heat conduction (SciPy)

Bottom held at {c.sink:g} K, all other surfaces including the cavity insulated.
Copper and dielectric conductivities are {c.k_cu:g} and {c.k_gap:g} W/(m K).
Perfect thermal contact.

Peak {s['peak_K']:.9g} K, rise {s['peak_rise_K']:.6g} K at (x, z) = {s['hotspot_um']} µm.
Input {s['heat_in_W']:.6g} W, removed {s['heat_out_W']:.6g} W.
Normalized thermal error {s['thermal_error']:.2e}.

![Temperature rise](temperature.png)

"""
    if "transport_history" in s:
        text += "\n[Transport step history](history.csv)\n"
        text += f"""
## Transient atomic transport

Uniform initial density, all copper boundaries blocking. D = {c.diffusivity:g} m²/s,
signed effective charge = {c.charge:g} e. Duration {c.duration:g} s over {c.steps} steps.
Illustrative coefficients. Fixed driving fields, no calibrated lifetime prediction.
Heat of transport {c.heat_transport:g} eV, atomic volume {c.atomic_volume:g} m³.
Only enabled forces contribute.

Final C/C₀ range {s["min_relative_density"]:.9g} to {s["max_relative_density"]:.9g}.
Minimum location (x,z) in µm: {s.get("minimum_location_um","uniform within tolerance")}.
Left and right via minima {s["left_min_relative_density"]:.9g} and {s["right_min_relative_density"]:.9g}.
Maximum relative mass error {s["transport_mass_error"]:.3g}.

![Density change](transport.png)
"""
    if "new_void_volume_um3" in s:
        text += f"""
## Void evolution estimate

Peak new porosity {100*s['peak_porosity']:.6g}%, additional void volume {s['new_void_volume_um3']:.6g} µm³.
Fixed mesh with irreversible local damage. The existing cavity is excluded.
The damage model does not update the driving fields. See damage.csv for time history.

![Damage estimate](damage.png)
"""
        if s["physics"]["failure"]:
            crossing = s["threshold_time_s"]
            outcome = (
                f"first reached at {crossing:g} s"
                if crossing is not None
                else f"not reached by {c.duration:g} s"
            )
            text += f"\nResistance increase {100*s['final_resistance_change']:.6g}%. The {100*c.failure_fraction:g}% threshold was {outcome}. This is an uncalibrated screening result.\n"
    if "mechanical_error" in s:
        text += f"""
## Plane strain (SciPy)

Bottom supported vertically and lower left fixed horizontally. Other faces traction free.
Perfect bonding. Stress-free reference {c.stress_free:g} K.
{"Local temperature drives thermal strain." if s["physics"]["expansion"] else "Expansion off. No applied load, so zero stress is expected."}

| Quantity | Result |
|---|---:|
| Maximum displacement | {s["max_displacement_m"]*1e9:.6g} nm |
| Area-average copper von Mises stress | {s["cu_mean_vm_Pa"]:.6g} Pa |
| Maximum copper von Mises stress | {s["cu_max_vm_Pa"]:.6g} Pa |
| Copper hydrostatic stress (tension positive) | {s["cu_min_hydro_Pa"]:.6g} to {s["cu_max_hydro_Pa"]:.6g} Pa |
| Relative equilibrium residual | {s["mechanical_error"]:.3g} |

Corner peaks can depend on mesh size. See mechanics.vtu for element stresses.

![Mechanical fields](mechanics.png)
"""
    text += f"""
![Simulation output](preview.png)

## Reproduce from the project root

```sh
{s["command"]}
```

See [log.txt](log.txt) for solver diagnostics and [summary.json](summary.json) for input values, software versions and source fingerprint.
"""
    (folder / "report.md").write_text(text, encoding="utf-8")


def run(
    c,
    backend="scipy",
    mesh_only=False,
    output=None,
    physics=Physics(),
    preset="default",
):
    if mesh_only:
        physics = Physics(False, False, False)
    mesh_only = not (physics.electrical or physics.mechanics or physics.diffusion)
    mode = "mesh" if mesh_only else backend if physics.electrical else "scipy"
    now = datetime.now(timezone.utc)
    root = Path(output) if output else ROOT / "results"
    root.mkdir(exist_ok=True, parents=True)
    name = f"{now:%Y%m%dT%H%M%SZ}_p{c.pitch:g}_r{c.radius:g}_{mode}_"
    folder = Path(mkdtemp(prefix=name, dir=root))
    print("Output:", folder)
    with runlog.run_log(folder) as log:
        active = ", ".join(k for k, v in asdict(physics).items() if v) or "mesh only"
        log(f"{now.isoformat()} | {mode} | {active}")
        log(
            f"Input | radius {c.radius:g} um | pitch {c.pitch:g} um | mesh {c.size:g} um | mean current {c.current:g} A"
        )
        c.check()
        physics.check()
        return _simulate(c, backend, physics, preset, mesh_only, mode, now, folder, log)


def _simulate(c, backend, physics, preset, mesh_only, mode, now, folder, log):
    runlog.stage("MESH")
    log("Meshing | Gmsh")
    xy, cu, gap = generate(c, folder / "domain.msh")
    runlog.finite("node coordinates", xy)
    quality = runlog.mesh_checks(log, xy, cu, gap)
    log(f"Mesh | {len(xy)} nodes | {len(cu)} copper + {len(gap)} dielectric triangles")
    command = f"python main.py --preset {preset} " + (
        " ".join(f"--{k} {v}" for k, v in asdict(c).items())
    )
    command += " --mesh-only" if mesh_only else f" --backend {backend}"
    if not mesh_only:
        command += "".join(
            " --" + ("" if enabled else "no-") + key
            for key, enabled in asdict(physics).items()
        )
    fingerprint = hashlib.sha256()
    for file in sorted(ROOT.glob("*.py")):
        fingerprint.update(file.name.encode() + b"\0" + file.read_bytes())
    s = {
        "utc": now.isoformat(),
        "backend": mode,
        "parameters": asdict(c),
        "physics": asdict(physics),
        "preset": preset,
        "units": "geometry in micrometres, current in amperes, k in W/(m K), sink and stress_free in K, young in Pa, cte in 1/K",
        "conductivity_S_m": SIGMA,
        "mesh_checks": quality,
        "nodes": len(xy),
        "copper": len(cu),
        "dielectric": len(gap),
        "triangles": len(cu) + len(gap),
        "command": command,
        "versions": versions(mode),
        "source_sha256": fingerprint.hexdigest(),
    }
    sigma = None
    sol = None
    rise = None
    if physics.electrical:
        runlog.stage("ELECTRICAL")
        log("Solving | electrical" + (" and steady heat" if physics.thermal else ""))
        try:
            sol, source, heat, sigma, history = electrothermal.solve(
                c, physics, xy, cu, gap, backend
            )
        except electrothermal.ConvergenceError as exc:
            s.update(status="failed", error=str(exc), feedback_history=exc.history)
            (folder / "failure.json").write_text(json.dumps(s, indent=2))
            raise
        s.update(sol[-1])
        if physics.feedback:
            s.update(
                feedback_history=history,
                sigma_min=float(sigma.min()),
                sigma_max=float(sigma.max()),
                reference_K=electrothermal.REFERENCE_K,
            )
        if physics.thermal:
            cells, rise, q, stats = heat
            s.update(
                stats,
                thermal_backend="scipy",
                thermal_bc="bottom fixed at sink, other boundaries insulated",
            )
        runlog.summary(log, c, s, "electrical")
        runlog.stage("OUTPUT")
        export(folder / "copper.vtu", sol, source, sigma if physics.feedback else None)
        if physics.thermal:
            temperature(folder, c, xy, cells, rise, q)
    if physics.mechanics:
        runlog.stage("MECHANICS")
        log("Solving | plane strain")
        cells, u, fields_out, stats = mechanics.solve(
            c, xy, cu, gap, rise if physics.expansion else None
        )
        s.update(stats)
        runlog.summary(log, c, s, "mechanics")
        runlog.stage("OUTPUT")
        stress_maps(folder, xy, cells, u, fields_out)
    if physics.diffusion:
        runlog.stage("TRANSPORT")
        log("Solving | transient transport, backward Euler")
        domain = sol
        if domain is None:
            import numpy as np

            used, inverse = np.unique(cu.ravel(), return_inverse=True)
            domain = (xy[used], inverse.reshape(-1, 3), None, None, None)
        observer = (
            Porosity(c, xy, cu, domain, sigma, physics.failure)
            if physics.voids
            else None
        )
        hydro = (
            fields_out["hydrostatic_Pa"][: len(cu)]
            if physics.stress_migration
            else None
        )

        def diagnostics(metrics):
            s["transport_checks"] = metrics
            runlog.time_checks(log, c, physics, metrics)

        density, flux, stats = transport.solve(
            c,
            domain,
            cu,
            rise,
            physics.electromigration,
            hydro,
            physics.thermomigration,
            observer,
            diagnostics,
        )
        s.update(stats)
        if observer is not None:
            runlog.stage("DAMAGE")
            s.update(observer.export(folder))
        runlog.summary(log, c, s, "transport")
        runlog.stage("OUTPUT")
        concentration(folder, domain, density, flux)
    runlog.stage("OUTPUT")
    picture(folder / "preview.png", c, xy, cu, gap, sol)
    record(folder, c, s)
    report = (folder / "report.md").read_text(encoding="utf-8")
    print(
        "\n".join(
            line
            for line in report.split("## Reproduce")[0].splitlines()
            if not line.startswith("![")
        )
    )
    return s


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description="2D via pair, fixed total current")
    cli.add_argument("--preset", choices=["default", "tsv"], default="default")
    units = {
        "duty": "rectangular pulse duty fraction, current is cycle average",
        "atomic_volume": "atomic volume (m³)",
        "heat_transport": "signed heat of transport (eV)",
        "growth_time": "porosity relaxation time (s)",
        "nucleation": "relative density deficit for nucleation",
        "failure_fraction": "fractional resistance increase",
        "diffusivity": "constant atomic diffusivity (m²/s)",
        "charge": "signed effective charge number",
        "duration": "transport time (s)",
        "steps": "number of backward Euler steps",
        "stress_free": "stress-free temperature (K)",
        **{f"young_{m}": "Young modulus (Pa)" for m in ("cu", "gap")},
        **{f"nu_{m}": "Poisson ratio" for m in ("cu", "gap")},
        **{f"cte_{m}": "thermal expansion coefficient (1/K)" for m in ("cu", "gap")},
        "alpha": "resistivity coefficient in 1/K",
        "tolerance": "absolute residual in K",
        "iterations": "maximum feedback solves",
        "relaxation": "feedback damping factor (0,1]",
        "current": "A",
        "sink": "K",
        "k_cu": "W/(m K)",
        "k_gap": "W/(m K)",
    }
    for f in fields(Config):
        cli.add_argument(
            "--" + f.name,
            type=int if f.name in ("iterations", "steps") else float,
            help=units.get(f.name, "µm"),
        )
    for f in fields(Physics):
        cli.add_argument(
            "--" + f.name,
            action=argparse.BooleanOptionalAction,
            default=f.default,
            help=f"default {f.default}",
        )
    cli.add_argument("--mesh-only", action="store_true")
    cli.add_argument("--backend", choices=["fenicsx", "scipy"], default="scipy")
    args = vars(cli.parse_args())
    preset = args.pop("preset")
    base = asdict(TSV if preset == "tsv" else Config())
    physics = Physics(**{f.name: args.pop(f.name) for f in fields(Physics)})
    backend = args.pop("backend")
    mesh_only = args.pop("mesh_only")
    base.update({k: v for k, v in args.items() if v is not None})
    try:
        run(Config(**base), backend, mesh_only, physics=physics, preset=preset)
    except (ValueError, electrothermal.ConvergenceError) as exc:
        cli.error(str(exc))
