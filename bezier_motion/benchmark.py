"""Headless, reproducible measurements; reference/plot costs are excluded."""

import argparse
import csv
import json
import platform
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy

from .curve import example_curves
from .motion import ArcLengthTable, build_table, motion_parameters
from .plotting import plot_results
from .quadrature import QUADRATURE_RULES, positive_integer
from .reference import ReferenceArc


RULES = [(rule.name, rule.method, rule.q) for rule in QUADRATURE_RULES]


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def speed_cv(distances, times):
    speeds = np.diff(distances)/np.diff(times)
    mean = float(np.mean(speeds))
    return float(np.std(speeds)/mean) if mean > 0 else 0.0


@dataclass(frozen=True)
class TimedMotion:
    table: ArcLengthTable
    parameters: np.ndarray
    targets: np.ndarray
    build_seconds: float
    lookup_seconds: float


def _time_motion(curve, m, method, q, times, duration, repeats):
    """Time only table construction and time-to-parameter lookup."""
    build_times, lookup_times = [], []
    for _ in range(repeats):
        start = perf_counter()
        table = build_table(curve, m, method, q or 2)
        build_times.append(perf_counter()-start)
    for _ in range(repeats):
        start = perf_counter()
        _, parameters, targets = motion_parameters(table, times, duration)
        lookup_times.append(perf_counter()-start)
    return TimedMotion(table, parameters, targets,
                       float(np.median(build_times)), float(np.median(lookup_times)))


def _evaluate_motion(curve, measured, reference, times, fractions,
                     ideal_t, ideal_positions, uniform_s):
    """Return summary metrics and sample arrays, outside algorithm timing."""
    table = measured.table
    exact_nodes = reference.arcs(table.t)
    achieved = reference.arcs(measured.parameters)
    exact_table = ArcLengthTable(table.t, exact_nodes)
    interp_t = exact_table.inverse(fractions*reference.length)
    interp_s = reference.arcs(interp_t)
    inverse_residual = achieved-measured.targets
    target_bias = measured.targets-fractions*reference.length
    total_error = achieved-fractions*reference.length
    position_errors = np.linalg.norm(
        curve.position(measured.parameters)-ideal_positions, axis=-1,
    )
    metrics = {
        "length_estimate": table.length, "length_reference": reference.length,
        "length_abs_error": abs(table.length-reference.length),
        "quadrature_table_max_error": float(np.max(abs(table.s-exact_nodes))),
        "inverse_residual_max": float(np.max(abs(inverse_residual))),
        "interpolation_only_max_error": float(np.max(abs(interp_s-fractions*reference.length))),
        "target_bias_max": float(np.max(abs(target_bias))),
        "motion_arc_max_error": float(np.max(abs(total_error))),
        "position_max_error": float(np.max(position_errors)),
        "arc_speed_cv": speed_cv(achieved, times),
        "uniform_t_speed_cv": speed_cv(uniform_s, times),
    }
    samples = {
        "tau": times, "t_uniform": fractions, "t_arc": measured.parameters,
        "t_reference": ideal_t, "s_target": measured.targets,
        "s_verified_reference": achieved, "s_ideal_reference": fractions*reference.length,
        "inverse_residual": inverse_residual, "target_bias": target_bias,
        "total_arc_error": total_error, "position_error": position_errors,
    }
    return metrics, samples


def run_benchmark(output="results", panels=(4, 8, 16, 32, 64), samples=81,
                  repeats=5, duration=5.0, curve_names=None, plots=True):
    repeats = positive_integer(repeats, "repeats")
    samples = positive_integer(samples, "samples")
    panels = [positive_integer(m, "m") for m in panels]
    if samples < 3 or not panels or not np.isfinite(duration) or duration <= 0:
        raise ValueError("Need samples >= 3, nonempty panels and duration > 0")
    curves = example_curves()
    names = list(curves) if curve_names is None else list(curve_names)
    if not names or any(name not in curves for name in names):
        raise ValueError("Unknown or empty curve selection")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    times = np.linspace(0, duration, samples)
    fractions = times/duration
    summary, motion_rows, reference_info = [], [], {}
    for name in names:
        curve = curves[name]
        reference_start = perf_counter()
        tight, loose = ReferenceArc(curve, 1e-12), ReferenceArc(curve, 1e-9)
        ideal_t = np.array([tight.inverse(f*tight.length) for f in fractions])
        loose_t = np.array([loose.inverse(f*loose.length) for f in fractions])
        ideal_positions = curve.position(ideal_t)
        uniform_s = tight.arcs(fractions)
        max_reference_arc_delta = abs(tight.length-loose.length)
        max_reference_t_delta = float(np.max(abs(ideal_t-loose_t)))
        reference_seconds = perf_counter()-reference_start
        for label, method, q in RULES:
            for m in panels:
                measured = _time_motion(curve, m, method, q, times, duration, repeats)
                reference_start = perf_counter()
                metrics, sample_values = _evaluate_motion(
                    curve, measured, tight, times, fractions,
                    ideal_t, ideal_positions, uniform_s,
                )
                loose_achieved = loose.arcs(measured.parameters)
                max_reference_arc_delta = max(
                    max_reference_arc_delta,
                    float(np.max(abs(sample_values["s_verified_reference"]-loose_achieved))),
                )
                row = {
                    "curve": name, "method": label, "m": m, "q": q or "",
                    "g_evaluations_per_build": measured.table.evaluations,
                    "g_evaluations_all_timed_builds": measured.table.evaluations*repeats,
                    **metrics,
                    "build_seconds_median": measured.build_seconds,
                    "lookup_batch_seconds_median": measured.lookup_seconds,
                    "samples": samples, "duration": duration, "repeats": repeats,
                }
                summary.append(row)
                for i in range(len(times)):
                    motion_rows.append({
                        "curve": name, "method": label, "m": m,
                        **{key: float(values[i]) for key, values in sample_values.items()},
                    })
                reference_seconds += perf_counter()-reference_start
        stable = (max_reference_arc_delta <= 50e-9*max(1, tight.length)
                  and max_reference_t_delta <= 50e-9)
        reference_info[name] = {
            "points": curve.points.tolist(), "length": tight.length,
            "loose_tolerance": 1e-9, "tight_tolerance": 1e-12,
            "max_arc_change": max_reference_arc_delta,
            "max_inverse_t_change": max_reference_t_delta,
            "stability_check_passed": stable,
            "stability_arc_threshold": 50e-9*max(1, tight.length),
            "stability_t_threshold": 50e-9,
            "tight_reference_g_evaluations": tight.evaluations,
            "loose_reference_g_evaluations": loose.evaluations,
            "reference_seconds": reference_seconds,
            "quad_max_reported_error": tight.max_quad_error_estimate,
        }
        print(f"{name}: L_ref={tight.length:.12g}; reference stable={stable}", flush=True)
    write_csv(output/"summary.csv", summary)
    write_csv(output/"motion.csv", motion_rows)
    metadata = {
        "python": platform.python_version(), "numpy": np.__version__,
        "scipy": scipy.__version__, "platform": platform.platform(),
        "panels": panels, "samples": samples, "repeats": repeats, "duration": duration,
        "timing": "Median wall seconds; build includes Golub-Welsch, g and cumulative table. "
                  "Lookup batch includes motion_parameters at all fixed timestamps. "
                  "Reference, metrics, plotting, CSV and imports excluded. No warmup; caches are not flushed.",
        "counts": "g counts are scalar abscissas per build and across timed repeats. "
                  "Shared rule endpoints reused. Reference calls cached and counted separately.",
        "speed": "CV uses independently integrated arc increments / fixed delta_tau, not chords. "
                 "CV=0 by convention for stationary curve; it does not imply nonzero speed.",
        "reference": reference_info,
    }
    (output/"metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    if plots:
        plot_results(summary, output)
    if not all(r["stability_check_passed"] for r in reference_info.values()):
        raise RuntimeError("Reference stability failed; inspect metadata.json before using results")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="results")
    parser.add_argument("--m", type=int, nargs="+", default=[4, 8, 16, 32, 64])
    parser.add_argument("--samples", type=int, default=81)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--duration", type=float, default=5)
    parser.add_argument("--curves", nargs="+", choices=list(example_curves()))
    parser.add_argument("--no-plots", action="store_true")
    args = parser.parse_args()
    run_benchmark(args.output, args.m, args.samples, args.repeats,
                  args.duration, args.curves, not args.no_plots)


if __name__ == "__main__":
    main()
