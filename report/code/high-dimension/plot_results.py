"""Draw the two figures from a high-dimensional experiment's summary.csv."""

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter


DIMENSIONS = (1, 2, 4, 6)
SEEDS = (7, 17, 27)
FD_COLOR = "#12716a"
STAGES = {"adam": ("Adam", "#6454a1", "^"), "lbfgs": ("Adam + L-BFGS", "#b6501c", "D")}


@dataclass(frozen=True)
class Measurement:
    d: int
    key: str
    n_or_seed: int
    percent: float
    seconds: float


def read_measurements(path):
    measurements = []
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"d", "method", "N", "seed", "stage", "relative_rmse", "total_seconds"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Missing columns in {path}: {sorted(required - set(reader.fieldnames or []))}")
        for row in reader:
            method, stage = row["method"], row["stage"]
            if (method, stage) not in {("fd", "solve"), ("pinn", "adam"), ("pinn", "lbfgs")}:
                raise ValueError(f"Unknown method or stage on line {reader.line_num}: {method}, {stage}")
            key = "fd" if method == "fd" else stage
            d = int(row["d"])
            n_or_seed = int(row["N"] if method == "fd" else row["seed"])
            if d not in DIMENSIONS or (method == "pinn" and n_or_seed not in SEEDS):
                raise ValueError(f"Unexpected dimension or seed on line {reader.line_num}")
            if (d, key, n_or_seed) in seen:
                raise ValueError(f"Duplicate result on line {reader.line_num}: {(d, key, n_or_seed)}")
            seen.add((d, key, n_or_seed))
            percent = float(row["relative_rmse"]) * 100
            seconds = float(row["total_seconds"])
            if not math.isfinite(seconds) or seconds <= 0 or not math.isfinite(percent) or percent < 0:
                raise ValueError(f"Invalid error or timing on line {reader.line_num}")
            measurements.append(Measurement(d, key, n_or_seed, percent, seconds))
    if not measurements:
        raise ValueError(f"No completed configurations in {path}")
    return measurements


def style_axis(axis, errors):
    if 0 in errors:
        positive = [error for error in errors if error > 0]
        axis.set_yscale("symlog", linthresh=min(positive + [1]) / 2)
    else:
        axis.set_yscale("log")
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#d9dfe1", linewidth=0.7)
    axis.set_axisbelow(True)
    axis.axhline(1, ls=(0, (4, 3)), color="#535b60", lw=1, zorder=1)


def export(fig, path):
    fig.savefig(path, dpi=200, bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print(path)


def marker_legend(marker, color, label):
    return Line2D([], [], marker=marker, markersize=7, color=color, linestyle="none", label=label)


def plot_dimension(rows, path):
    euler = {r.d: r.percent for r in rows if r.key == "fd" and r.n_or_seed == 16}
    pinn = {d: [r.percent for r in rows if r.key == "lbfgs" and r.d == d] for d in DIMENSIONS}
    medians = [median(pinn[d]) if pinn[d] else math.nan for d in DIMENSIONS]
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    fig.subplots_adjust(left=0.13, right=0.97, bottom=0.22, top=0.82)
    fig.suptitle("Terminal error as spatial dimension increases", fontsize=16, fontweight="bold")
    style_axis(ax, list(euler.values()) + [v for group in pinn.values() for v in group])
    ax.plot(DIMENSIONS, [euler.get(d, math.nan) for d in DIMENSIONS], "o-",
            color=FD_COLOR, label="Explicit Euler, 16 intervals per axis", lw=1.6, zorder=3)
    _, color, marker = STAGES["lbfgs"]
    ax.plot(DIMENSIONS, medians, color=color, marker=marker, lw=1.6, zorder=3,
            label="Refined PINN, median and seed range")
    for d, center in zip(DIMENSIONS, medians):
        values = pinn[d]
        if values:
            ax.errorbar(d, center, yerr=[[center-min(values)], [max(values)-center]],
                        fmt="none", color=color, capsize=4, lw=1.3, zorder=2)
    if not euler and not any(pinn.values()):
        ax.text(0.5, 0.5, "No N=16 or refined PINN results yet", ha="center", transform=ax.transAxes)
    ax.set_xticks(DIMENSIONS)
    ax.set_xlim(0.6, 6.4)
    ax.set_xlabel("Spatial dimension")
    ax.set_ylabel("Relative RMSE (%)")
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.91),
               ncol=2, frameon=False, fontsize=9)
    seed_counts = ", ".join(f"{d}D {len(pinn[d])}/3" for d in DIMENSIONS)
    fig.text(0.13, 0.035, "Dashed line: 1% target.   Refined PINN seeds: " + seed_counts + ".",
             fontsize=8.6, color="#39454a")
    export(fig, path)


def plot_cost(rows, path):
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.10, right=0.975, bottom=0.16, top=0.79, wspace=0.18, hspace=0.32)
    fig.suptitle("Accuracy and time to the first batch of answers", fontsize=16, fontweight="bold")
    errors = [row.percent for row in rows]
    for d, ax in zip(DIMENSIONS, axes.flat):
        group = [row for row in rows if row.d == d]
        style_axis(ax, errors)
        ax.set_xscale("log")
        ax.set_title(f"{d}D", fontsize=12, fontweight="bold", loc="left")
        grid = sorted((row for row in group if row.key == "fd"), key=lambda r: r.n_or_seed)
        ax.plot([r.seconds for r in grid], [r.percent for r in grid], "o-", color=FD_COLOR, lw=1.1)
        for r in grid:
            ax.annotate(f"N={r.n_or_seed}", (r.seconds, r.percent), xytext=(5, 5),
                        textcoords="offset points", fontsize=8, color=FD_COLOR)
        counts = []
        for stage, (label, color, marker) in STAGES.items():
            runs = [row for row in group if row.key == stage]
            counts.append(f"{label} {len(runs)}/3")
            if not runs:
                continue
            times = [r.seconds for r in runs]
            errors_stage = [r.percent for r in runs]
            ax.scatter(times, errors_stage, s=24, c=color, alpha=0.65, zorder=3)
            ax.plot(median(times), median(errors_stage), marker=marker, linestyle="none", markerfacecolor="none",
                    markeredgecolor=color, markeredgewidth=1.7, markersize=10, zorder=4)
        if not group:
            ax.text(0.5, 0.5, "No completed runs", ha="center", va="center", transform=ax.transAxes)
        elif any(sum(row.key == stage for row in group) != len(SEEDS) for stage in STAGES):
            ax.set_title("  /  ".join(counts), fontsize=8, loc="right", color="#39454a")
        ax.margins(x=0.13, y=0.15)
    fig.supylabel("Relative RMSE (%)", x=0.02)
    fig.supxlabel("Setup, solve or train, and first query (seconds)", y=0.08)
    handles = [marker_legend("o", FD_COLOR, "Explicit Euler (N = intervals per axis)")]
    for label, color, marker in STAGES.values():
        handles.append(Line2D([], [], marker=marker, markerfacecolor="none", markeredgewidth=1.7,
                              color=color, linestyle="none", label=f"PINN: {label}"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.92), ncol=3, frameon=False)
    fig.text(0.10, 0.025, "PINN dots show individual runs. Open markers show medians of time and error. "
             "Dashed line: 1% target.", fontsize=9, color="#39454a")
    export(fig, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Directory containing summary.csv")
    args = parser.parse_args()
    try:
        rows = read_measurements(args.results / "summary.csv")
    except (OSError, ValueError) as exc:
        parser.exit(2, f"{exc}\n")
    destination = args.results / "figures"
    destination.mkdir(exist_ok=True)
    plot_dimension(rows, destination / "error_by_dimension.png")
    plot_cost(rows, destination / "accuracy_vs_cost.png")


if __name__ == "__main__":
    main()
