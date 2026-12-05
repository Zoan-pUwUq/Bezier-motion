"""Experiments for report section III: accuracy, cost and Gauss configuration.

Run from the repository root:

    python -m bezier_motion.experiments               # TN1, TN2 and TN3
    python -m bezier_motion.experiments tn2           # one experiment
    python -m bezier_motion.experiments --output ket_qua_thuc_nghiem.md

TN1  accuracy and observed convergence order of the four rules (vary m)
TN2  fewest evaluations of g that reach an error threshold
TN3  fixed budget N = q*m: more Gauss nodes or more subintervals?

The error is |L_num - L_ref|. The two straight lines use their exact length 3;
the other curves use the adaptive reference in reference.py. Errors below
FLOOR are printed as "< 10^-11": the reference cannot tell them apart.
Tables are printed in Markdown with Vietnamese labels, ready for the report.
"""

import argparse
from functools import lru_cache
import math
import platform
import time

import numpy as np
import scipy

from .curve import example_curves
from .motion import build_table
from .reference import ReferenceArc

FLOOR = 1e-11
RULES = (("Gauss 1", "gauss", 1), ("Hình thang", "trapezoid", None),
         ("Simpson", "simpson", None), ("Gauss 2", "gauss", 2))
PRECISION = {"Gauss 1": 1, "Hình thang": 1, "Simpson": 3, "Gauss 2": 3}
EXACT_LENGTH = {"uniform_line": 3.0, "nonuniform_line": 3.0}
SMOOTH_CURVES = ("s_curve", "loop")
TN1_PANELS = (4, 8, 16, 32, 64, 128, 256)
TN2_THRESHOLDS = (1e-4, 1e-6, 1e-8, 1e-10)
TN3_BUDGETS = (32, 128)
TN3_NODES = (1, 2, 4, 8, 16)
EXPERIMENTS = ("tn1", "tn2", "tn3")

CURVES = example_curves()
SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


# ---------- numbers ----------
@lru_cache(maxsize=None)
def reference(name):
    """Reference length and the error estimate reported by quad."""
    if name in EXACT_LENGTH:
        return EXACT_LENGTH[name], 0.0
    arc = ReferenceArc(CURVES[name])
    return arc.length, arc.max_quad_error_estimate


@lru_cache(maxsize=None)
def length_error(name, m, method, q):
    """|L_num - L_ref| and the number of evaluations of g."""
    table = build_table(CURVES[name], m, method, q or 2)
    return abs(table.length - reference(name)[0]), table.evaluations


def fewest_evaluations(name, method, q, eps):
    """Smallest m with error <= eps (doubling, then bisection).

    Assumes the error decreases with m, as it does for the smooth curves used.
    """
    hi = 1
    while length_error(name, hi, method, q)[0] > eps:
        hi *= 2
        if hi > 2**24:
            raise RuntimeError(f"{name}/{method}: threshold {eps} not reached")
    lo = hi // 2 + 1 if hi > 1 else 1
    while lo < hi:
        mid = (lo + hi) // 2
        if length_error(name, mid, method, q)[0] <= eps:
            hi = mid
        else:
            lo = mid + 1
    return length_error(name, hi, method, q)[1]


def order(name, m, method, q):
    """Observed order log2(E_m / E_2m), or None when either error is below FLOOR."""
    a, b = length_error(name, m, method, q)[0], length_error(name, 2*m, method, q)[0]
    return math.log2(a/b) if a > FLOOR and b > FLOOR else None


# ---------- formatting (Vietnamese decimal comma, Unicode exponents) ----------
def sci(x, digits=1):
    if x == 0:
        return "0"
    exponent = math.floor(math.log10(x))
    mantissa = round(x / 10**exponent, digits)
    if mantissa >= 10:
        mantissa, exponent = mantissa / 10, exponent + 1
    return f"{mantissa:.{digits}f}".replace(".", ",") + "·10" + str(exponent).translate(SUPERSCRIPT)


def power10(x):
    """1e-11 -> '10⁻¹¹' (for thresholds that are powers of ten)."""
    return "10" + str(round(math.log10(x))).translate(SUPERSCRIPT)


def err(x, exact=False):
    """Error cell; reference-based errors below FLOOR are not resolvable."""
    return sci(x) if exact or x >= FLOOR else "< " + power10(FLOOR)


def num(x, digits=2):
    return f"{x:.{digits}f}".replace(".", ",")


def count(n):
    return f"{n:,}".replace(",", " ")


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |",
             "|---|" + "---:|" * (len(header) - 1)]
    lines += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(lines)


# ---------- experiments ----------
def setup():
    rows = []
    for name in SMOOTH_CURVES:
        length, estimate = reference(name)
        rows.append([f"`{name}`", num(length, 15), sci(estimate), "đạt" if estimate < FLOOR else "**KHÔNG ĐẠT**"])
    return "\n\n".join([
        "## III.1. Kiểm tra lời giải tham chiếu",
        "Hai đường thẳng dùng đáp án giải tích L = 3. Các đường còn lại dùng `quad` "
        f"(dung sai yêu cầu 10⁻¹²); ngưỡng phân biệt sai số là {power10(FLOOR)}.",
        table(["Đường cong", "L_ref", "Ước lượng sai số của quad", f"Nhỏ hơn ngưỡng {power10(FLOOR)}?"], rows),
    ])


def tn1():
    labels = [label for label, _, _ in RULES]
    nonuniform = [err(length_error("nonuniform_line", 16, method, q)[0], exact=True) for _, method, q in RULES]
    uniform = [err(length_error("uniform_line", 16, method, q)[0], exact=True) for _, method, q in RULES]
    at64 = [err(length_error("s_curve", 64, method, q)[0]) for _, method, q in RULES]
    orders = {name: [num(order(name, 32, method, q)) for _, method, q in RULES] for name in SMOOTH_CURVES}
    main = table(["", *labels], [
        ["Độ chuẩn xác (lý thuyết)", *[PRECISION[label] for label in labels]],
        ["E_L, `uniform_line` (g hằng số, m = 16)", *uniform],
        ["E_L, `nonuniform_line` (g bậc 2, m = 16)", *nonuniform],
        ["E_L, `s_curve`, m = 64", *at64],
        ["Bậc hội tụ đo được, `s_curve` (m = 32 → 64)", *orders["s_curve"]],
        ["Bậc hội tụ đo được, `loop` (m = 32 → 64)", *orders["loop"]],
    ])
    detail = table(["m", *labels], [
        [m, *[err(length_error("s_curve", m, method, q)[0]) for _, method, q in RULES]] for m in TN1_PANELS
    ])
    e = {label: length_error("s_curve", 64, method, q)[0] for label, method, q in RULES}
    ratio_by_m = ", ".join(
        f"m = {m}: {sci(length_error('s_curve', m, 'gauss', 1)[0] / length_error('s_curve', m, 'gauss', 2)[0])}"
        for m in (16, 32, 64))
    return "\n\n".join([
        "## TN1. Độ chính xác và bậc hội tụ (mục III.2)",
        "**Bảng 1.**", main,
        "**Chi tiết: E_L theo m trên `s_curve`.**", detail,
        "**Số liệu cho phần nhận xét:**",
        "\n".join([
            f"- Ở cùng m = 64 (`s_curve`): hình thang / Gauss 1 = {num(e['Hình thang'] / e['Gauss 1'])}; "
            f"Simpson / Gauss 2 = {num(e['Simpson'] / e['Gauss 2'])}.",
            f"- Gauss 1 / Gauss 2 theo m (`s_curve`): {ratio_by_m}.",
        ]),
    ])


def tn2():
    blocks = ["## TN2. Chi phí để đạt ngưỡng sai số (mục III.3)"]
    labels = [label for label, _, _ in RULES]
    for name in SMOOTH_CURVES:
        cost = {eps: {label: fewest_evaluations(name, method, q, eps) for label, method, q in RULES}
                for eps in TN2_THRESHOLDS}
        rows = [[f"ε = {power10(eps)}", *[count(cost[eps][label]) for label in labels]]
                for eps in TN2_THRESHOLDS]
        notes = [
            f"- ε = {power10(eps)}: Gauss 2 cần ít hơn Gauss 1 "
            f"{num(cost[eps]['Gauss 1'] / cost[eps]['Gauss 2'], 0)} lần; tiết kiệm "
            f"{1 - cost[eps]['Gauss 2'] / cost[eps]['Simpson']:.0%} so với Simpson."
            for eps in TN2_THRESHOLDS
        ]
        blocks += [f"**Số lần tính g ít nhất để E_L ≤ ε, `{name}`.**",
                   table(["Ngưỡng", *labels], rows), "\n".join(notes)]
    return "\n\n".join(blocks)


def tn3():
    blocks = ["## TN3. Lựa chọn số nút Gauss q và số khoảng con m (mục III.3)"]
    for budget in TN3_BUDGETS:
        rows, notes = [], []
        for name in SMOOTH_CURVES:
            errors = [length_error(name, budget // q, "gauss", q)[0] for q in TN3_NODES]
            below = [e < FLOOR for e in errors]
            best = [b for b in below] if any(below) else [e == min(errors) for e in errors]
            cells = [f"**{err(e)}**" if is_best else err(e) for e, is_best in zip(errors, best)]
            rows.append([f"`{name}`", *cells])
            winners = [str(q) for q, is_best in zip(TN3_NODES, best) if is_best]
            notes.append(f"- `{name}`: " + (f"sai số nhỏ hơn ngưỡng từ q = {winners[0]}" if any(below)
                                            else f"tốt nhất tại q = {winners[0]} (m = {budget // int(winners[0])})") + ".")
        header = ["Đường cong", *[f"q = {q} (m = {budget // q})" for q in TN3_NODES]]
        blocks += [f"**Ngân sách N = q × m = {budget}: E_L.**", table(header, rows), "\n".join(notes)]
    return "\n\n".join(blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("experiments", nargs="*", metavar="tn1|tn2|tn3",
                        help="experiments to run (default: all)")
    parser.add_argument("--output", help="also write the Markdown report to this file")
    args = parser.parse_args()
    chosen = args.experiments or list(EXPERIMENTS)
    unknown = sorted(set(chosen) - set(EXPERIMENTS))
    if unknown:
        parser.error(f"unknown experiment(s): {', '.join(unknown)}; choose from tn1, tn2, tn3")
    start = time.perf_counter()
    sections = [
        "# Kết quả thực nghiệm mục III",
        f"Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}, "
        f"{platform.system()} {platform.machine()}.",
        setup(),
    ]
    sections += [{"tn1": tn1, "tn2": tn2, "tn3": tn3}[name]() for name in EXPERIMENTS if name in chosen]
    report = "\n\n".join(sections) + "\n"
    print(report)
    print(f"(Thời gian chạy: {time.perf_counter() - start:.1f} s)")
    if args.output:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(report)
        print(f"Đã ghi: {args.output}")


if __name__ == "__main__":
    main()
