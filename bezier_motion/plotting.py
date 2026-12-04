"""Benchmark plots; Matplotlib is imported only when plotting is requested."""

from .quadrature import QUADRATURE_RULES


def plot_results(rows, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    for name in dict.fromkeys(row["curve"] for row in rows):
        fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
        for rule in QUADRATURE_RULES:
            group = sorted(
                [row for row in rows if row["curve"] == name and row["method"] == rule.name],
                key=lambda row: row["m"],
            )
            evaluations = [row["g_evaluations_per_build"] for row in group]
            for axis, metric in zip(axes.flat[:3], [
                "length_abs_error", "motion_arc_max_error", "build_seconds_median",
            ]):
                axis.loglog(evaluations, [max(row[metric], 1e-16) for row in group],
                            "o-", label=rule.name)
            axes[1, 1].plot([row["m"] for row in group],
                            [row["interpolation_only_max_error"] for row in group],
                            "o-", label=rule.name)
        for axis, title in zip(axes.flat, [
            "Length absolute error (floor 1e-16)", "Motion arc error (floor 1e-16)",
            "Build median [s]", "Interpolation-only arc error",
        ]):
            axis.set_title(title)
            axis.set_xlabel("g evaluation points" if axis is not axes[1, 1] else "m panels")
            axis.grid(True, alpha=0.25)
            axis.legend(fontsize=8)
        fig.suptitle(f"Bezier Motion Lab — {name}")
        fig.savefig(output/f"{name}.png", dpi=150)
        plt.close(fig)
