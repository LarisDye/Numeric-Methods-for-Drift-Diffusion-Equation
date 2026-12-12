"""Rebuild the terminal-error figure from the CSVs bundled with this report."""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import NullLocator


ROOT = Path(__file__).resolve().parent.parent
OUTPUT = ROOT / "figures" / "pinn_results.png"
T = 0.5
DARK = "#363c5a"
TEAL = "#137b74"
OCHRE = "#b27538"


def configure_fonts():
    office = Path("/Applications/Microsoft Word.app/Contents/Resources/DFonts")
    for filename in ("Simsun.ttc", "times.ttf", "timesbd.ttf"):
        path = office / filename
        if path.is_file():
            font_manager.fontManager.addfont(str(path))
    available = {font.name for font in font_manager.fontManager.ttflist}
    latin = next(name for name in ("Times New Roman", "Liberation Serif", "DejaVu Serif")
                 if name in available)
    chinese = next((name for name in ("SimSun", "Songti SC", "Noto Serif CJK SC",
                                      "Source Han Serif SC", "Microsoft YaHei",
                                      "PingFang SC", "Noto Sans CJK SC",
                                      "WenQuanYi Zen Hei") if name in available), None)
    plt.rcParams.update({
        "font.family": [latin, chinese] if chinese else [latin],
        "font.size": 8.5, "axes.titlesize": 9.6, "axes.linewidth": .55,
        "xtick.major.width": .55, "ytick.major.width": .55, "legend.fontsize": 7.6,
        "axes.unicode_minus": False, "axes.labelpad": 2, "xtick.major.pad": 3,
        "ytick.major.pad": 2, "mathtext.fontset": "stix", "savefig.facecolor": "white",
    })
    return chinese is not None


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def single_profile_errors():
    errors = defaultdict(list)
    for folder in ("positive", "positive_other"):
        for row in read_rows(ROOT / "nonnegative" / folder / "metrics.csv"):
            if float(row["t"]) == T:
                errors[row["case"], row["variant"]].append(float(row["rmse"]))
    return errors


def new_position_errors():
    errors = defaultdict(list)
    for row in read_rows(ROOT.parents[1] / "exp11-pinn-centers" / "results" / "heldout_by_seed.csv"):
        if float(row["t"]) == T:
            errors[row["method"], row["coverage"]].append(100 * float(row["relative_rmse"]))
    return errors


def draw_single_profiles(ax, cn):
    cases = ["baseline", "center", "near", "compact"]
    data = single_profile_errors()
    models = [
        ("original", "原硬约束" if cn else "Original", DARK, "o", -.115),
        ("positive", "非负结构" if cn else "Nonnegative", TEAL, "D", .115),
    ]
    for method, label, color, marker, offset in models:
        values = [data[case, method] for case in cases]
        if any(len(group) != 3 for group in values):
            raise ValueError(f"Expected three seed measurements per initial condition for {method}")
        medians = np.array([np.median(group) for group in values])
        low = medians - [min(group) for group in values]
        high = [max(group) for group in values] - medians
        ax.errorbar(np.arange(4) + offset, medians, yerr=(low, high), fmt=marker,
                    color=color, ms=4.0, lw=.85, capthick=.8, capsize=2.3, label=label)

    ax.set_xlim(-.42, 3.42)
    ax.set_ylim(8e-6, .009)
    ax.set_yticks([1e-5, 1e-4, 1e-3], labels=[r"$10^{-5}$", r"$10^{-4}$", r"$10^{-3}$"])
    ax.set_xticks(range(4), ["光滑基准", "中央窄峰", "近边界峰", "紧支撑峰"] if cn
                  else ["Smooth", "Central", "Near edge", "Compact"], fontsize=8.2)
    ax.set_ylabel("终态 RMSE" if cn else "Terminal RMSE")
    ax.text(0, 1.26, "A    各初值单独训练" if cn else "A    Separate fits",
            transform=ax.transAxes, ha="left", fontsize=10)
    ax.legend(loc="lower left", bbox_to_anchor=(-.035, 1.01), frameon=False, ncol=2,
              columnspacing=1.0, handletextpad=.12, handlelength=1.65, borderaxespad=0)


def draw_new_positions(ax, cn):
    errors = new_position_errors()
    regions = ("interpolation", "extrapolation")
    methods = [
        ("vanilla", "普通网络" if cn else "Plain", DARK, "o", -.18),
        ("envelope", "仅峰形" if cn else "Peak only", OCHRE, "^", 0),
        ("guided", "峰形＋网络" if cn else "Guided", TEAL, "D", .18),
    ]
    for method, label, color, marker, offset in methods:
        groups = [errors[method, region] for region in regions]
        counts = [4, 2] if method == "envelope" else [12, 6]
        if [len(group) for group in groups] != counts:
            raise ValueError(f"Unexpected number of held-out measurements for {method}")
        medians = [np.median(group) for group in groups]
        ax.plot(np.arange(2) + offset, medians, linestyle="none", marker=marker,
                ms=4.6, color=color, label=label)
        if method == "guided":
            for i, value in enumerate(medians):
                ax.annotate(f"{value:.2f}%", (i + offset, value), xytext=(0, 6),
                            textcoords="offset points", ha="center", fontsize=7.8, color=color)

    ax.set_xlim(-.42, 1.45)
    ax.set_ylim(.58, 145)
    ax.set_yticks([1, 3, 10, 30, 100], labels=["1", "3", "10", "30", "100"])
    ax.set_xticks([0, 1], labels=["训练范围内", "训练范围外"] if cn
                  else ["Within range", "Outside range"])
    ax.set_ylabel("终态相对 RMSE（%）" if cn else "Relative RMSE (%)")
    ax.text(0, 1.26, "B    同一模型预测新位置" if cn else "B    Held-out positions",
            transform=ax.transAxes, ha="left", fontsize=10)
    ax.legend(loc="lower left", bbox_to_anchor=(-.07, 1.01), frameon=False, ncol=3,
              columnspacing=.35, handletextpad=.10, handlelength=.85, borderaxespad=0, fontsize=7.4)


def main():
    chinese = configure_fonts()
    fig, axes = plt.subplots(1, 2, figsize=(15.7 / 2.54, 6.05 / 2.54),
                             gridspec_kw={"width_ratios": [1.10, 1]})
    fig.subplots_adjust(left=.084, right=.985, bottom=.17, top=.76, wspace=.36)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#757979")
        ax.tick_params(length=2)
        ax.grid(axis="y", which="major", lw=.42, color="#c8d2d3")
        ax.set_axisbelow(True)
        ax.set_yscale("log")
        ax.yaxis.set_minor_locator(NullLocator())

    draw_single_profiles(axes[0], chinese)
    draw_new_positions(axes[1], chinese)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT, dpi=380)
    plt.close(fig)


if __name__ == "__main__":
    main()
