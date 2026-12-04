# Bézier Motion Lab

An interactive Python project for a **Scientific Computing** course: reshape a cubic Bézier curve, compare two ways of moving along it, and measure how numerical integration affects the result.

Both markers follow the same curve and share a completion time:

- **Orange — uniform parameter:** advances the curve parameter `t` uniformly. Its speed generally varies.
- **Blue — arc-length lookup:** advances the commanded distance uniformly and uses an inverse lookup table to find `t`. Its speed is approximately constant, with accuracy limited by integration and interpolation.

The numerical focus is Gauss–Legendre quadrature, including a Golub–Welsch implementation, compared with the trapezoidal and Simpson rules. The theoretical starting point is Section 6.4, *Methods Based on Precision*, in Mark H. Holmes’s *Introduction to Scientific Computing and Data Analysis* (Springer, 2016).

![Bézier Motion Lab interface showing control points, two markers, speed profiles, and numerical controls](results/gui.png)

## Contents

- [Features](#features)
- [Installation](#installation)
- [Using the application](#using-the-application)
- [Mathematical background](#mathematical-background)
- [Numerical methods](#numerical-methods)
- [Benchmarking](#benchmarking)
- [Saved results](#saved-results)
- [Python API and verification](#python-api-and-verification)
- [Project structure](#project-structure)
- [Limitations](#limitations)
- [References](#references)

## Features

- Drag four control points of a single planar cubic Bézier curve.
- Compare uniform-parameter motion with approximate constant-speed motion over the same duration.
- Switch between Gauss–Legendre with one or two nodes, the trapezoidal rule, and Simpson’s rule.
- Adjust the number of integration panels and the completion time.
- Inspect instantaneous speed profiles and the observed gap between animation updates.
- Run benchmarks independently of the GUI, exporting CSV data, reference metadata, and plots.
- Validate against analytic examples and independent adaptive integration with bracketed root finding.
- Use the numerical core from Python without importing the GUI.

## Installation

### Requirements

| Dependency | Minimum version | Role |
|---|---|---|
| Python | 3.10 | Runtime |
| NumPy | 1.24 | Array operations and curve evaluation |
| SciPy | 1.10 | Eigensolver, reference integration, and root finding |
| Matplotlib | 3.7 | Desktop interface and benchmark plots |

Interactive use requires a desktop session. Benchmarks and image export can run without a display.

### Set up the environment

After cloning or downloading the repository, open a terminal in its root directory and create a virtual environment:

```bash
python -m venv .venv
```

Activate it on Linux or macOS:

```bash
source .venv/bin/activate
```

Or in Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

Install the project and its Python dependencies:

```bash
python -m pip install -e .
```

The editable installation also provides the `bezier-lab` and `bezier-benchmark` commands. Run the examples below with this environment activated.

## Using the application

Launch the desktop interface:

```bash
python -m bezier_motion
```

Equivalent installed command:

```bash
bezier-lab
```

The initial configuration is the S-shaped curve, Gauss 2, `m = 64`, and `T = 5` seconds.

| Control | Behavior |
|---|---|
| Drag `P0` … `P3` with the left mouse button | Reshape the curve; playback stops and returns to the start. Geometry updates while dragging; the arc-length table and speed plot update on release. |
| **Play / Pause** | Start, pause, or resume playback; start again after completion. |
| **Restart** | Return to the start, preserving whether playback is running. |
| **m panels** | Choose 4–512 uniform parameter intervals; rebuild the table and reset playback time. |
| **T [s]** | Choose a shared completion time of 1–20 seconds, in increments of 0.25 seconds; reset playback time. |
| Method selector | Choose Gauss 1, Gauss 2, Trapezoid, or Simpson; rebuild and reset playback time. |

The target speed is derived from the estimated total length: `v_target = L_est / T`. The speed plot uses the chain rule for the implemented motion, rather than distances between rendered marker positions. At lookup knots it uses a one-sided derivative; endpoint values describe motion approaching completion.

Playback uses a monotonic clock. The GUI requests updates every 20 ms, but simulation time comes from elapsed time, not a frame counter. Actual update intervals depend on system load.

### Export an image without a display

```bash
python -m bezier_motion --snapshot gui-preview.png
```

This saves the initial interface and exits. The destination’s parent directory must already exist.

Show all GUI options with:

```bash
python -m bezier_motion --help
```

## Mathematical background

### Curve and arc length

For control points $P_0,P_1,P_2,P_3\in\mathbb{R}^2$, the cubic Bézier curve is

$$
B(t)=(1-t)^3P_0+3(1-t)^2tP_1+3(1-t)t^2P_2+t^3P_3,\qquad t\in[0,1].
$$

Its derivative is

$$
B'(t)=3(1-t)^2(P_1-P_0)+6(1-t)t(P_2-P_1)+3t^2(P_3-P_2).
$$

Define the arc-length integrand and cumulative length by

$$
g(t)=\lVert B'(t)\rVert_2,\qquad s(t)=\int_0^t g(u)\,du,\qquad L=s(1).
$$

| Symbol | Meaning |
|---|---|
| `t` | Curve parameter in `[0, 1]` |
| `tau` | Simulation time in seconds |
| `m` | Number of uniform integration panels over the parameter domain |
| `q` | Number of Gauss nodes per panel |
| `L_est` | Total length estimated by the selected quadrature rule |
| `T` | Shared completion time |
| `v_target` | Commanded speed, `L_est / T` |

The curve parameter `t` is not simulation time. Increasing `t` uniformly generally does not produce constant speed because `g(t)` varies.

### From elapsed time to position

The algorithm partitions `[0, 1]` into `m` equal panels, integrates `g` on each panel, and stores cumulative lengths at the panel boundaries. Linear interpolation of the inverse table maps a target distance to a parameter value.

For nonnegative elapsed time:

```text
f = min(tau / T, 1)
v_target = L_est / T

t_uniform = f
s_target = min(v_target * tau, L_est)
t_arc = inverse_lookup(s_target)

orange_position = B(t_uniform)
blue_position = B(t_arc)
```

For a nonzero length estimate, both trajectories reach `P3` at `tau = T`. The blue marker follows a uniformly increasing **target distance**; `s_target` is not an independently verified measurement of distance traveled.

For a curve with positive length, speed and duration satisfy $T=L/v$. The application takes `T` as input and derives speed using `L_est`. A stationary curve has zero length and both markers remain in place; `T` then serves only as a playback duration, without evaluating `0/0`.

## Numerical methods

All production quadrature rules use a uniform parameter partition. Endpoint samples are reused where applicable.

| Rule | Samples on each panel | Polynomial precision | Total evaluations of `g` per table build |
|---|---|---:|---:|
| Gauss 1 | One interior node; midpoint rule | Degree 1 | `m` |
| Gauss 2 | Two interior nodes | Degree 3 | `2m` |
| Trapezoidal | Two endpoints | Degree 1 | `m + 1` |
| Simpson | Endpoints and midpoint | Degree 3 | `2m + 1` |

Simpson’s rule is applied separately to each of the `m` panels using its midpoint. Consequently, `m` does not need to be even. Counts refer to scalar sampling points, including when many points are evaluated in one vectorized Python call.

### Golub–Welsch

The project constructs the Legendre Jacobi matrix itself. It has zero diagonal and off-diagonal entries

$$
\beta_k=\frac{k}{\sqrt{4k^2-1}},\qquad k=1,\ldots,q-1.
$$

SciPy’s `eigh_tridiagonal` solves this symmetric eigenvalue problem. The eigenvalues are the nodes $x_i$ on `[-1, 1]`; for normalized eigenvectors $V$, the weights are $w_i=2V_{0i}^2$. The one-node case is handled directly with node 0 and weight 2. Nodes and weights are mapped to each integration panel.

For `q = 2`, the nodes are $\pm 1/\sqrt{3}$ and both weights are 1. On a panel $[a,b]$, each node becomes $(a+b)/2+(b-a)x_i/2$ and each weight is multiplied by $(b-a)/2$.

This is a Golub–Welsch implementation using a library eigensolver; it does not replace the construction with `leggauss`. The Python function supports any positive integer `q`, while the GUI and benchmark compare `q = 1` and `q = 2`.

### Precision and error

In exact arithmetic, a `q`-node Gauss–Legendre rule integrates polynomials of degree at most `2q - 1` exactly. For a sufficiently smooth integrand on a panel of width $h$, the one- and two-node remainders are

$$
I-Q_1=\frac{h^3}{24}g''(\xi_1),\qquad
I-Q_2=\frac{h^5}{4320}g^{(4)}(\xi_2),
$$

for suitable points inside that panel. Under the required smoothness assumptions, the composite errors are of order $O(m^{-2})$ and $O(m^{-4})$, respectively. The trapezoidal rule has order 2 and Simpson’s rule has order 4 under their corresponding assumptions.

Although `B'(t)` is quadratic, its norm is generally the square root of a quartic polynomial. Thus, `g(t)` is generally not a polynomial covered by the precision guarantee. At stationary parameters where `B'(t) = 0`, `g` may lose smoothness and the usual convergence orders may not apply.

## Benchmarking

The benchmark runs independently of the GUI and does not need a desktop. To reproduce the default experiment while keeping the supplied results intact:

```bash
python -m bezier_motion.benchmark --output results_reproduced
```

Equivalent installed command:

```bash
bezier-benchmark --output results_reproduced
```

### Options and examples

| Option | Default | Purpose |
|---|---|---|
| `--output` | `results` | Destination directory; created if needed |
| `--m` | `4 8 16 32 64` | Positive panel counts to compare |
| `--samples` | `81` | Fixed time samples, including both endpoints; at least 3 |
| `--repeats` | `5` | Positive repetition count for each timing measurement |
| `--duration` | `5` | Positive shared completion time in seconds |
| `--curves` | All six curves | Select one or more named cases |
| `--no-plots` | Disabled | Export data without generating plots |

Compare finer grids and more time samples:

```bash
python -m bezier_motion.benchmark --m 8 32 128 --samples 101 --repeats 7 --duration 5 --output results_custom
```

Run a smaller experiment without plots:

```bash
python -m bezier_motion.benchmark --curves s_curve cusp --m 8 32 --no-plots --output results_small
```

Use `python -m bezier_motion.benchmark --help` for the CLI reference. Each run replaces matching output files in its destination directory; choose a new directory to retain earlier measurements.

### Benchmark cases

| Case | Purpose |
|---|---|
| `uniform_line` | Analytic baseline: `B(t) = (3t, 0)`, `s(t) = 3t`, `L = 3` |
| `nonuniform_line` | Straight geometry with nonuniform parameterization; `L = 3`, but inverse interpolation still matters |
| `s_curve` | General planar curve with varying parameter speed |
| `loop` | Closed curve whose traveled arc length differs from displacement |
| `cusp` | Collinear curve with reversals and stationary parameters; `L = 2 sqrt(3) / 3` |
| `stationary` | Four coincident points; zero-length edge case |

### Independent reference

Reference arc lengths use adaptive `scipy.integrate.quad`; inverse reference values use `scipy.optimize.brentq` with the bracket `[0, 1]`. Stationary parameters are supplied as integration breakpoints. This path is independent of the production quadrature and lookup table, and integration warnings are treated as errors.

The reference is evaluated with absolute and relative tolerances of `1e-9`, then `1e-12`, with corresponding root-finding tolerances. The benchmark records changes in arc lengths at evaluated parameters and in inverse parameters at the fixed reference targets. Its stability thresholds are `50e-9 * max(1, L_ref)` for arc length and `50e-9` for the parameter. A failed stability check raises an error after the output files have been written for inspection. This is a numerical stability check, not a rigorous error certificate.

### Output files and metrics

| Output | Contents |
|---|---|
| `summary.csv` | One row per curve/method/panel-count configuration: errors, evaluation counts, speed variation, and timings |
| `motion.csv` | Values at each fixed time: parameters, target and reference distances, and signed error components |
| `metadata.json` | Library versions, platform, settings, control points, reference tolerances, stability checks, and reference costs |
| `<curve>.png` | Four plots per curve: length error, motion arc error, build time, and interpolation-only error |

The principal error columns are:

| Metric | Interpretation |
|---|---|
| `length_abs_error` | Absolute difference between `L_est` and `L_ref` |
| `quadrature_table_max_error` | Maximum cumulative quadrature error at table boundaries |
| `inverse_residual_max` | Maximum absolute difference between verified arc length at the lookup parameter and `s_target`; includes table and inverse-interpolation effects |
| `interpolation_only_max_error` | Inverse-interpolation error using reference lengths at the same table boundaries, isolating interpolation from production quadrature |
| `target_bias_max` | Maximum absolute difference between `f * L_est` and `f * L_ref`, where `f = tau / T` |
| `motion_arc_max_error` | Maximum absolute difference between verified arc length at the lookup parameter and the ideal `f * L_ref` |
| `position_max_error` | Maximum Euclidean distance from the reference constant-speed position |
| `arc_speed_cv`, `uniform_t_speed_cv` | Coefficient of variation of average speeds over fixed time intervals; smaller values indicate more uniform interval speeds |

At each time sample, the signed errors satisfy

```text
total_arc_error = inverse_residual + target_bias
```

The maxima of these components need not add up to the maximum total error. Speed statistics use independently integrated arc-length increments divided by time increments, rather than chord distances or commanded distances. The stationary case uses CV = 0 by convention.

### Timing and display effects

- `build_seconds_median` includes Gauss node/weight generation where applicable, evaluation of `g`, panel integration, and cumulative table construction.
- `lookup_batch_seconds_median` measures time-to-parameter mapping for the entire fixed time grid; it excludes position evaluation and rendering.
- Reference calculations, quality metrics, imports, plotting, and file output are outside both algorithm timers. Reference evaluation counts and costs are recorded separately.
- Timing reports medians over the requested repetitions, without a separate warmup or CPU-cache flush. Evaluation counts are recorded both per build and across all timed builds.
- Mathematical errors are evaluated at fixed times independently of GUI FPS. The GUI’s observed frame gap describes update timing; it does not measure end-to-end screen latency or quadrature error.

Error and build-time plots use the number of `g` evaluations on the horizontal axis. The interpolation-only plot uses `m`. Logarithmic error plots display a floor of `1e-16`; raw CSV values retain zeros and smaller errors. Runtime comparisons also depend on eigensolver overhead, vectorization, and system load.

## Saved results

The supplied [summary](results/summary.csv) contains **120 configurations**: six curves, four rules, and five panel counts. The [motion data](results/motion.csv) contains **9,720 time samples**, using 81 timestamps over 5 seconds per configuration. The [metadata](results/metadata.json) records five timing repetitions and passing reference-stability checks for all six curves.

For the saved S-curve experiment with `m = 64`:

| Rule | Evaluations of `g` | Length absolute error | Maximum motion arc error |
|---|---:|---:|---:|
| Gauss 1 | 64 | 9.332e-4 | 1.333e-3 |
| Gauss 2 | 128 | 7.710e-9 | 1.337e-3 |
| Trapezoidal | 65 | 1.866e-3 | 1.343e-3 |
| Simpson | 129 | 1.157e-8 | 1.337e-3 |

The large improvement in length accuracy from Gauss 2 does not translate into a similar improvement in motion accuracy at this grid size: inverse interpolation remains significant. Small differences in total motion error can also result from cancellation between error components. These measurements do not establish that Gauss always wins.

![Saved S-curve benchmark comparing length error, motion error, build time, and interpolation error](results/s_curve.png)

The saved runtime environment was Python 3.14.10, NumPy 2.5.5, and SciPy 1.18.1 on Linux x86_64. These artifacts document the supplied run; they are not a claim that every later code revision has been benchmarked. Re-run the benchmark to obtain measurements for your checkout and machine.

## Python API and verification

The core can be used without opening a window. This example also serves as an analytic smoke check:

```python
import numpy as np
from bezier_motion import CubicBezier, build_table, motion_parameters

curve = CubicBezier([[0, 0], [1, 0], [2, 0], [3, 0]])
table = build_table(curve, m=64, method="gauss", q=2)

tau = np.array([0.0, 2.5, 5.0])
t_uniform, t_arc, s_target = motion_parameters(table, tau, duration=5.0)
positions = curve.position(t_arc)

np.testing.assert_allclose(table.length, 3.0, rtol=0, atol=1e-12)
np.testing.assert_allclose(t_arc, [0.0, 0.5, 1.0], rtol=0, atol=1e-12)
np.testing.assert_allclose(positions[:, 0], s_target, rtol=0, atol=1e-12)

print(f"Estimated length: {table.length:.6f}")
print("Arc parameters:", t_arc)
print("Positions:", positions)
```

Expected values are length `3`, parameters `[0, 0.5, 1]`, and positions `[(0, 0), (1.5, 0), (3, 0)]`, up to floating-point rounding.

`build_table` accepts `method="gauss"`, `"trapezoid"`, or `"simpson"`; `q` is used for Gauss only. `motion_parameters` returns uniform parameters, lookup parameters, and commanded distances. `table.inverse(distance)` supports arrays and clamps finite distances to the table range. The package also exposes `golub_welsch(q)` and `motion_speeds(curve, table, tau, duration)`.

Verification in this checkout consists of the analytic example and the independently referenced benchmark. A standalone automated test suite is not currently included.

## Project structure

```text
bezier_motion/
├── __init__.py       # Public numerical API; no GUI imports
├── __main__.py       # python -m bezier_motion entry point
├── curve.py          # Cubic Bézier geometry and benchmark cases
├── quadrature.py     # Golub–Welsch, composite rules, evaluation counts
├── motion.py         # Arc-length table, inverse lookup, motion and speeds
├── reference.py      # Independent adaptive integration and root finding
├── benchmark.py      # Measurements, metrics, and data export
├── plotting.py       # Headless benchmark figures
├── playback.py       # Monotonic playback state and timing
├── rendering.py      # Matplotlib rendering and blitting
└── gui.py            # Interactive desktop interface and controls
results/              # Supplied CSV data, metadata, and figures
pyproject.toml        # Packaging, dependencies, and CLI entry points
README.md             # Setup, usage, methods, and interpretation
```

The numerical modules are separate from GUI, rendering, and playback concerns. The benchmark calls the numerical core directly rather than driving the interface.

## Limitations

- The application handles one cubic Bézier segment in 2D. Multi-segment paths, 3D, gravity, and machine learning are outside its scope.
- Production integration uses uniform panels and the inverse table uses linear interpolation. Clenshaw–Curtis and adaptive production partitions are possible extensions, not implemented features. Adaptive integration is used only for the reference.
- Fine quadrature alone does not guarantee uniform speed. Coarse inverse tables and stationary parameters can cause substantial speed variation; some coarse-grid cases can be less uniform than uniform-parameter motion.
- Fixed evaluation timestamps can miss extrema between samples. Increasing `--samples` improves temporal coverage without making the result a rigorous bound.
- Reference tolerance tightening checks numerical stability rather than providing an interval-arithmetic certificate.
- Manual desktop interaction and end-to-end display latency are not established by the supplied screenshot or by the numerical benchmark.
- Timing results depend on the machine, dependency versions, and system load. The six example curves do not represent every possible control-point configuration.

## References

1. Mark H. Holmes, *Introduction to Scientific Computing and Data Analysis*, Springer, 2016. Section 6.4, *Methods Based on Precision*. [Publisher page](https://link.springer.com/book/10.1007/978-3-319-30256-0).
2. SciPy documentation: [eigh_tridiagonal](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh_tridiagonal.html), [quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.quad.html), and [brentq](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.brentq.html).
