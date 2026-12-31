"""Small, line-buffered per-run diagnostic record. No global logging handlers."""

from contextlib import contextmanager
from time import perf_counter
from traceback import extract_tb


@contextmanager
def run_log(folder):
    start = perf_counter()
    with (folder / "log.txt").open("w", encoding="utf-8", buffering=1) as stream:

        def log(message):
            print(f"{perf_counter()-start:7.2f}s  {message}", file=stream)

        try:
            yield log
        except (Exception, KeyboardInterrupt) as exc:
            history = getattr(exc, "history", None)
            if history:
                log(
                    f"Last feedback step {len(history)} | residual {history[-1]['residual_K']:.3g} K"
                )
            frame = extract_tb(exc.__traceback__)[-1]
            log(
                f"FAILED | {frame.name} line {frame.lineno} | {type(exc).__name__}: {exc}"
            )
            raise
        else:
            log(
                "COMPLETE | Single-run checks only. Mesh and time-step convergence require refinement."
            )


def summary(log, c, s):
    if "resistance_mOhm" in s:
        log(
            f"DC | R {s['resistance_mOhm']:.6g} mOhm | left/right {s['left_percent']:.4f}/{s['right_percent']:.4f}% | max balance error {s['max_balance_error']:.2e}"
        )
    if "power_uW" in s:
        log(
            f"Joule | {s['power_uW']:.6g} uW | duty {c.duty:g} | power error {s['power_error']:.2e}"
        )
    if "peak_K" in s:
        log(
            f"Heat | peak rise {s['peak_rise_K']:.6g} K | removed {s['heat_out_W']*1e6:.6g} uW | balance error {s['thermal_error']:.2e}"
        )
    if "feedback_history" in s:
        h = s["feedback_history"]
        log(
            f"Feedback | converged in {len(h)}/{c.iterations} | undamped residual {h[0]['residual_K']:.3g} -> {h[-1]['residual_K']:.3g} K | tolerance {c.tolerance:g} K"
        )
    if "mechanical_error" in s:
        log(
            f"Mechanics | Cu mean von Mises {s['cu_mean_vm_Pa']:.6g} Pa | equilibrium residual {s['mechanical_error']:.2e}"
        )
    if "transport_history" in s:
        log(
            f"Transport | {c.steps} x {c.duration/c.steps:g} s | max element Pe {s['transport_max_pe']:.3g} (limit 2) | mass error {s['transport_mass_error']:.2e} | solve residual {s['transport_residual']:.2e}"
        )
        log(
            f"Final C/C0 | {s['min_relative_density']:.9g} to {s['max_relative_density']:.9g} | via minima L {s['left_min_relative_density']:.9g}, R {s['right_min_relative_density']:.9g}"
        )
        point = s.get("minimum_location_um")
        if point and (abs(point[0]) < 1e-8 or abs(point[0] - c.length) < 1e-8):
            log(
                "NOTE | Minimum density at a blocking terminal. Check via minima before interpreting damage."
            )
    if "peak_porosity" in s:
        log(
            f"Damage | estimated peak new porosity {100*s['peak_porosity']:.6g}% | fixed driving fields, uncalibrated"
        )
    if s.get("final_resistance_change") is not None:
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
