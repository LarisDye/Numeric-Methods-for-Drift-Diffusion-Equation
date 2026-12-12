"""Build both paper figures locally with NumPy and Matplotlib.

In this directory, run `python3 make_figures.py`.
"""

import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator


ARCHIVE = Path(__file__).resolve().parent
OUT = ARCHIVE / "figures"
RESULTS = ARCHIVE.parents[1] / "high-dimension/results/formal/summary.csv"
INK = "#293846"
TEAL = "#006F73"
OCHRE = "#AD5B1A"
GREY = "#627280"
PDF_METADATA = {"Creator": "guisheng-dai/archive/english-report/make_figures.py", "CreationDate": None}


def walk_figure():
    a, diffusivity, time, start = 0.2, 0.05, 0.5, 1 / 8
    n_space, n_time = 64, 256
    h, dt = 1 / n_space, time / n_time
    r, s = diffusivity * dt / h**2, a * dt / (2 * h)
    p_left, p_stay, p_right = r - s, 1 - 2 * r, r + s

    def step(mass):
        updated = p_stay * mass
        updated[:-1] += p_left * mass[1:]
        updated[1:] += p_right * mass[:-1]
        return updated

    # The free lattice is wide enough to contain every reachable endpoint.
    free = np.zeros(2 * n_time + 1)
    free[n_time] = 1
    alive = np.zeros(n_space + 1)
    alive[round(start / h)] = 1
    for _ in range(n_time):
        free = step(free)
        alive = step(alive)
        alive[[0, -1]] = 0

    x_free = start + np.arange(-n_time, n_time + 1) * h
    x = np.arange(n_space + 1) * h
    inside = (0 < x_free) & (x_free < 1)
    inside_mass = free[inside].sum()
    surviving_mass = alive.sum()
    reentry_mass = inside_mass - surviving_mass
    assert np.isclose(free.sum(), 1) and 0 < surviving_mass < inside_mass < 1

    def payoff(position):
        return np.exp(-2 * position) * np.sin(np.pi * position)

    exact = payoff(start) * np.exp(-(diffusivity * np.pi**2 + 0.2) * time)
    print(f"Endpoint inside = {inside_mass:.10f}, surviving = {surviving_mass:.10f}, "
          f"hit and ended inside = {reentry_mass:.10f}")
    print(f"Endpoint-only payoff = {free[inside] @ payoff(x_free[inside]):.10f}, "
          f"killed payoff = {alive @ payoff(x):.10f}, continuum reference = {exact:.10f}")

    fig, (density, events) = plt.subplots(1, 2, figsize=(6.3, 2.58),
                                         gridspec_kw={"width_ratios": [1.85, 1]})
    fig.subplots_adjust(left=0.088, right=0.985, bottom=0.20, top=0.86, wspace=0.31)
    density.set_title("(a)  Endpoint distribution", loc="left")
    # The Gaussian is the diffusion-limit approximation to the free walk.
    positions = np.linspace(-0.45, 1.05, 500)
    variance = 2 * diffusivity * time
    normal = np.exp(-(positions - start - a * time)**2 / (2 * variance))
    normal /= np.sqrt(2 * np.pi * variance)
    density.fill_between(x, 0, alive / h, facecolor="#D6E9E5")
    density.plot(positions, normal, color=INK, label="Free Gaussian")
    density.plot(x_free[::4], free[::4] / h, linestyle="none", marker="o",
                 ms=3.4, mfc="white", mec=INK, mew=0.8, label="Free walk")
    density.plot(x, alive / h, color=TEAL, label="Surviving walk")
    for edge in [0, 1]:
        density.axvline(edge, color=GREY, lw=0.8, ls=(0, (3, 3)), zorder=0)
    density.set(xlim=(-0.45, 1.05), ylim=(0, 2.08), xticks=[-0.4, 0, 0.4, 0.8, 1],
                xticklabels=["−0.4", "0", "0.4", "0.8", "1"], yticks=[0, 0.5, 1, 1.5, 2],
                xlabel="Endpoint position", ylabel="Probability density")
    density.legend(loc="upper right", fontsize=7.6, handlelength=1.6,
                   handletextpad=0.45, borderpad=0.25, labelspacing=0.28,
                   frameon=True, facecolor="white", edgecolor="none", framealpha=1)

    events.set_title("(b)  Path probabilities", loc="left")
    events.axis("off")
    events.set(xlim=(0, 1), ylim=(0, 3))
    outcomes = [
        ("Ended inside", inside_mass, INK),
        ("Avoided both edges", surviving_mass, TEAL),
        ("Hit and ended inside", reentry_mass, OCHRE),
    ]
    for y, (label, prob, color) in zip([2.30, 1.27, 0.24], outcomes):
        events.text(0, y + 0.34, label, size=8.4, ha="left", va="center")
        events.text(1, y + 0.34, f"{prob:.1%}", size=8.6, color=color, weight="bold",
                    ha="right", va="center")
        events.barh(y, 1.0, height=0.15, color="#E7EAEB")
        events.barh(y, prob, height=0.15, color=color)
    fig.savefig(OUT / "boundary_paths.pdf", metadata=PDF_METADATA)
    plt.close(fig)


def dimension_figure():
    with RESULTS.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    dims = [1, 2, 4, 6]
    fd_rows, pinn_sets = [], []
    for d in dims:
        at_dim = [row for row in rows if int(row["d"]) == d]
        fd, = [row for row in at_dim if row["method"] == "fd"
               and row["stage"] == "solve" and row["N"] == "16"]
        refined = [row for row in at_dim if row["method"] == "pinn" and row["stage"] == "lbfgs"]
        assert sorted(int(row["seed"]) for row in refined) == [7, 17, 27]
        fd_rows.append(fd)
        pinn_sets.append(refined)

    fig, panels = plt.subplots(1, 2, figsize=(6.3, 2.69))
    fig.subplots_adjust(left=0.106, right=0.978, top=0.755, bottom=0.19, wspace=0.36)
    for ax, field, scale, title, unit in [
        (panels[0], "relative_rmse", 100, "(a)  Error at random queries", "Relative RMSE (%)"),
        (panels[1], "peak_bytes", 1 / 2**20, "(b)  Peak GPU memory", "Allocated memory (MiB)"),
    ]:
        fd_values = [float(row[field]) * scale for row in fd_rows]
        pinn_values = np.array([[float(row[field]) * scale for row in group] for group in pinn_sets])
        med = np.median(pinn_values, axis=1)
        lo, hi = pinn_values.min(axis=1), pinn_values.max(axis=1)
        ax.plot(dims, fd_values, color=TEAL, marker="s", ms=4.4, label="Explicit Euler, $N=16$")
        ax.errorbar(dims, med, yerr=[med-lo, hi-med], color=OCHRE, marker="o", ms=4.8,
                    ls="--", ecolor=OCHRE, elinewidth=1.1, capsize=2.6, capthick=1.1,
                    label="Refined PINN, three seeds")
        ax.set_title(title, loc="left")
        ax.set(xlim=(0.67, 6.32), xticks=dims, xlabel="Spatial dimension", ylabel=unit, yscale="log")
        ax.yaxis.set_minor_locator(NullLocator())
        ax.grid(axis="y", color="#E0E4E6", linewidth=0.65)
        ax.set_axisbelow(True)
        print(field, "explicit Euler:", np.round(fd_values, 6))
        print(field, "PINN [min, median, max]:", np.round(np.column_stack((lo, med, hi)), 6))
    panels[0].set(ylim=(0.0038, 5.5), yticks=[0.01, 0.1, 1, 3],
                  yticklabels=["0.01", "0.1", "1", "3"])
    panels[0].axhline(1, color=GREY, linewidth=1, linestyle=(0, (2, 3)), zorder=1)
    panels[1].set(ylim=(0.17, 650), yticks=[0.3, 1, 10, 100, 300],
                  yticklabels=["0.3", "1", "10", "100", "300"])
    handles, labels = panels[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 1.008),
               ncol=2, handlelength=2.1, handletextpad=0.6, columnspacing=2)
    fig.savefig(OUT / "dimension_tradeoff.pdf", metadata=PDF_METADATA)
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.75,
        "axes.edgecolor": GREY, "axes.labelcolor": INK, "axes.titleweight": "bold",
        "axes.titlesize": 9.7, "axes.titlepad": 7, "axes.labelsize": 8.6,
        "font.family": "DejaVu Sans", "font.size": 8.3, "text.color": INK,
        "xtick.color": GREY, "ytick.color": GREY, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "xtick.major.size": 3, "ytick.major.size": 3, "axes.labelpad": 3,
        "lines.linewidth": 1.55, "legend.frameon": False, "pdf.fonttype": 42,
    })
    OUT.mkdir(exist_ok=True)
    walk_figure()
    dimension_figure()
