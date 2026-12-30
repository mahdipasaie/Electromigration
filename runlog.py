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
