"""Run-local diagnostics. No global handlers or changes to solver settings."""

import csv
from contextlib import contextmanager, ExitStack
from contextvars import ContextVar
from pathlib import Path
from time import perf_counter
from traceback import extract_tb

import numpy as np

_active = ContextVar("simulation_log", default=None)


class Log:
    def __init__(self, folder, stack):
        self.folder = folder
        self.stack = stack
        self.stream = stack.enter_context(
            (folder / "log.txt").open("w", encoding="utf-8", buffering=1)
        )
        self.start = perf_counter()
        self.stage = "RUN"
        self.position = ""
        self.warnings = 0
        self.writers = {}

    def __call__(self, message, level="INFO", stage=None):
        if message.startswith("WARN | "):
            level, message = "WARNING", message[7:]
        self.warnings += level == "WARNING"
        print(
            f"{perf_counter()-self.start:7.2f}s [{level}] [{stage or self.stage}] {message}",
            file=self.stream,
        )

    def row(self, name, data):
        if name not in self.writers:
            stream = self.stack.enter_context(
                (self.folder / name).open(
                    "w", newline="", encoding="utf-8", buffering=1
                )
            )
            self.writers[name] = csv.DictWriter(stream, fieldnames=list(data))
            self.writers[name].writeheader()
        self.writers[name].writerow(data)


def stage(name, position=""):
    log = _active.get()
    if log:
        log.stage, log.position = name, position


def finite(field, values):
    bad = ~np.isfinite(values)
    if np.any(bad):
        index = tuple(map(int, np.unravel_index(np.argmax(bad), np.shape(values))))
        raise FloatingPointError(
            f"{field}{index} = {np.asarray(values)[index]} (nonfinite)"
        )


def force(name, values):
    stage(name)
    finite("driving force", values)
    log = _active.get()
    if log:
        log(f"Peak driving force {np.linalg.norm(values,axis=1).max():.4g} N/atom")


def stiffness(K, free):
    # For SPD stiffness matrices, diagonal spread bounds condition from below.
    log = _active.get()
    if log and free.any():
        d = K.diagonal()[free]
        finite("stiffness diagonal", d)
        if d.min() <= 0:
            raise ValueError("Nonpositive stiffness diagonal. Check supports and mesh.")
        spread = d.max() / d.min()
        log(f"Stiffness diagonal spread {spread:.3g} (condition lower bound)")
        if spread > 1e10:
            log("Check material contrast and distorted elements.", "WARNING")


def feedback(row):
    log = _active.get()
    if log:
        log.row("feedback.csv", row)
        if (
            row["residual_ratio"] is not None
            and row["residual_ratio"] > 1
            and not getattr(log, "growth_warned", False)
        ):
            log(
                f"Feedback residual grew at iteration {row['iteration']}. If sustained, check loading or reduce --relaxation.",
                "WARNING",
            )
            log.growth_warned = True


def timestep(i, steps, row):
    log = _active.get()
    if not log:
        return
    log.row("history.csv", dict(step=i, **row))
    if (10 * i) // steps != (10 * (i - 1)) // steps:
        log(
            f"Step {i}/{steps} | t {row['time_s']:g} s | C/C0 {row['minimum']:.7g}..{row['maximum']:.7g} | mass error {row['mass_error']:.2e}",
            stage="TRANSPORT",
        )


@contextmanager
def run_log(folder):
    with ExitStack() as stack:
        log = Log(folder, stack)
        token = _active.set(log)
        stack.callback(_active.reset, token)
        try:
            yield log
        except (Exception, KeyboardInterrupt) as exc:
            history = getattr(exc, "history", None)
            if history:
                log(
                    f"Last feedback step {len(history)} | residual {history[-1]['residual_K']:.3g} K"
                )
            frame = extract_tb(exc.__traceback__)[-1]
            level = (
                "CRITICAL"
                if isinstance(exc, (FloatingPointError, MemoryError))
                else "ERROR"
            )
            log(
                f"FAILED {log.position} | {Path(frame.filename).name}:{frame.lineno} {frame.name} | {type(exc).__name__}: {exc}",
                level,
            )
            raise
        else:
            status = (
                f"COMPLETE WITH WARNINGS ({log.warnings})"
                if log.warnings
                else "COMPLETE"
            )
            log(
                f"{status} | Mesh and time-step convergence require refinement.",
                stage="RUN",
            )


def summary(log, c, s, group):
    if group == "electrical":
        stage("ELECTRICAL")
        log(
            f"Peak |J| {s['peak_J_A_m2']:.4g} A/m² | R {s['resistance_mOhm']:.6g} mOhm | left/right {s['left_percent']:.4f}/{s['right_percent']:.4f}% | max balance error {s['max_balance_error']:.2e}"
        )
    if group == "electrical" and "power_uW" in s:
        stage("JOULE")
        log(
            f"Joule | {s['power_uW']:.6g} uW | duty {c.duty:g} | power error {s['power_error']:.2e}"
        )
    if group == "electrical" and "peak_K" in s:
        stage("THERMAL")
        log(
            f"T {s['min_K']:.8g}..{s['peak_K']:.8g} K | peak rise {s['peak_rise_K']:.6g} K | removed {s['heat_out_W']*1e6:.6g} uW | balance error {s['thermal_error']:.2e}"
        )
    if group == "electrical" and "feedback_history" in s:
        stage("COUPLING")
        h = s["feedback_history"]
        log(
            f"Relaxation {c.relaxation:g} | converged in {len(h)}/{c.iterations} | undamped residual {h[0]['residual_K']:.3g} -> {h[-1]['residual_K']:.3g} K | tolerance {c.tolerance:g} K"
        )
    if group == "mechanics":
        stage("MECHANICS")
        log(
            f"Max displacement {s['max_displacement_m']:.4g} m | Cu peak {s['cu_max_vm_Pa']:.5g} Pa | Cu mean von Mises {s['cu_mean_vm_Pa']:.6g} Pa | equilibrium residual {s['mechanical_error']:.2e}"
        )
    if group == "transport":
        stage("TRANSPORT")
        log(
            f"Transport | {c.steps} x {c.duration/c.steps:g} s | max element Pe {s['transport_max_pe']:.3g} (limit 2) | mass error {s['transport_mass_error']:.2e} | solve residual {s['transport_residual']:.2e}"
        )
        log(
            f"Final C/C0 | {s['min_relative_density']:.9g} to {s['max_relative_density']:.9g} | via minima L {s['left_min_relative_density']:.9g}, R {s['right_min_relative_density']:.9g}"
        )
        log(
            f"Max drift {s['max_drift_m_s']:.4g} m/s | max final normalized flux {s['max_flux_m_s']:.4g} m/s"
        )
        point = s.get("minimum_location_um")
        if point and (abs(point[0]) < 1e-8 or abs(point[0] - c.length) < 1e-8):
            log(
                "NOTE | Minimum density at a blocking terminal. Check via minima before interpreting damage."
            )
    if group == "transport" and "peak_porosity" in s:
        stage("DAMAGE")
        log(
            f"dt/growth time {c.duration/c.steps/c.growth_time:.3g} | estimated peak new porosity {100*s['peak_porosity']:.6g}% | fixed driving fields, uncalibrated"
        )
    if group == "transport" and s.get("final_resistance_change") is not None:
        t = s["threshold_time_s"]
        outcome = (
            f"first sampled at {t:g} s"
            if t is not None
            else f"not reached by {c.duration:g} s"
        )
        log(
            f"Screening | R change {100*s['final_resistance_change']:.6g}% | {100*c.failure_fraction:g}% threshold {outcome}"
        )


def mesh_checks(log, xy, cu, gap):
    """Measure actual triangle sizes, which can differ from Gmsh's target."""
    import numpy as np

    cells = np.vstack((cu, gap))
    p = xy[cells]
    edges = p - np.roll(p, 1, axis=1)
    lengths = np.linalg.norm(edges, axis=2)
    twice_area = abs(edges[:, 0, 0] * edges[:, 1, 1] - edges[:, 0, 1] * edges[:, 1, 0])
    quality = 2 * np.sqrt(3) * twice_area / np.sum(lengths**2, axis=1)
    worst = quality.argmin()
    log(
        f"Mesh resolution | edge min/median/max {lengths.min():.4g}/{np.median(lengths):.4g}/{lengths.max():.4g} um | min quality {quality[worst]:.3g} (1 equilateral)"
    )
    if quality[worst] < 0.2:
        x, z = p[worst].mean(axis=0)
        log(
            f"WARN | Thin triangle near ({x:.4g}, {z:.4g}) um. Inspect geometry clearance and local mesh sizing before trusting gradients."
        )
    return dict(
        min_edge_um=float(lengths.min()),
        max_edge_um=float(lengths.max()),
        min_triangle_quality=float(quality.min()),
    )


def time_checks(log, c, physics, metrics):
    dt = c.duration / c.steps
    fo = metrics["max_fourier"]
    co = metrics["max_courant"]
    cond = metrics["condition_1_estimate"]
    log(
        f"Transport resolution | min Cu altitude {metrics['min_altitude_um']:.4g} um | dt {dt:g} s | max Fo {fo:.3g} | max Co {co:.3g}"
    )
    log(
        f"Transport matrix | estimated condition (1-norm) {cond:.3g} | dt x rate bound {metrics['dt_rate_bound']:.3g}"
    )
    if cond > 1e10:
        log(
            "WARN | Poorly conditioned transport system. Check tiny elements, mesh grading and step size. A small residual may hide solution error."
        )
    if co == 0:
        log(
            "NOTE | Zero drift and uniform initial density. No transport transient expected."
        )
        return
    if fo > 1 or co > 1 or metrics["dt_rate_bound"] > 10:
        cause = "drift" if co > 1 else "diffusion" if fo > 1 else "fast mesh modes"
        log(
            f"WARN | Time resolution ({cause}): backward Euler may smooth fast changes. Compare --steps {2*c.steps} at fixed duration before trusting peaks or threshold times."
        )
    if physics.voids and dt > c.growth_time:
        log(
            f"WARN | dt exceeds porosity response time ({c.growth_time:g} s). Increase --steps to resolve the changing damage target."
        )
