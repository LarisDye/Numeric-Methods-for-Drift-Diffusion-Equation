"""Reproduce the four-profile comparison in Section 5.3 without changing the archive."""
import argparse
import csv
import math
from pathlib import Path
import shutil
from statistics import median
import subprocess
import sys

HERE = Path(__file__).resolve().parent
MAIN = Path("initial_function_comparison")
EXTRA = Path("pinn_feasibility")
BATCHES = {"positive": ("center", "compact"), "positive_other": ("near", "baseline")}
CASES = ("baseline", "center", "near", "compact")
SEEDS = (7, 17, 27)
TIMES = (1 / 32, 1 / 8, 1 / 2)


def rerun(out):
    # Several original scripts resolve results/ relative to their own source files.
    # Copy just the code so each output tree starts with no predictions or weights.
    out.mkdir(parents=True, exist_ok=False)
    for folder in (MAIN, EXTRA, Path("method_3_finite_difference"), Path("method_4_pinn")):
        for source in (HERE / folder).rglob("*"):
            if source.suffix in {".py", ".R", ".cpp"} and source.is_file():
                dest = out / source.relative_to(HERE)
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, dest)

    def python(script, *args):
        subprocess.run([sys.executable, "-B", script, *args], cwd=out, check=True)

    python(MAIN / "scripts/make_reference.py")
    subprocess.run(["Rscript", "--vanilla", MAIN / "scripts/run_fd.R"], cwd=out, check=True)
    python(MAIN / "scripts/run_pinn.py")
    python(MAIN / "scripts/compare.py")
    python(EXTRA / "projection/check_projection.py", "--project", MAIN)
    base = EXTRA / "nonnegative"
    for group, cases in BATCHES.items():
        python(base / "positivity_trial.py", "--project", MAIN, "--output", base / group,
               "--variant", "positive", "--cases", *cases)
    python(base / "summarize.py", base)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def check(root):
    """Recompute Table 8 from the 63 interior predictions, including clipping."""
    results = root / MAIN / "results"
    paired = root / EXTRA / "nonnegative"
    ref = {(r["case"], float(r["t"]), float(r["x"])): float(r["reference"])
           for r in read(results / "reference/profiles.csv")}
    data = {}

    def collect(row, model, seed):
        x, t = float(row["x"]), float(row["t"])
        if not (0 < x < 1 and t in TIMES):
            return
        case, pred = row["case"], float(row["prediction"])
        truth = ref[case, t, x]
        group = data.setdefault((case, model, seed, t), {})
        if x in group or not math.isfinite(pred) or not math.isfinite(truth):
            raise ValueError(f"Duplicate or nonfinite prediction: {row}")
        group[x] = pred, truth

    for row in read(results / "fd/profiles.csv"):
        if int(row["N"]) == 64:
            collect(row, row["method"], 0)
    for row in read(results / "pinn/profiles.csv"):
        collect(row, "original", int(row["seed"]))
    for batch in BATCHES:
        for row in read(paired / batch / "nodes.csv"):
            if row["variant"] == "positive":
                collect(row, "positive", int(row["seed"]))

    grid = {j / 64 for j in range(1, 64)}
    for key, points in data.items():
        if points.keys() != grid:
            raise ValueError(f"Expected 63 interior nodes for {key}")

    def scores(case, model, t, clip=False):
        seeds = SEEDS if model in ("original", "positive") else (0,)
        errors, minima = [], []
        for seed in seeds:
            points = data[case, model, seed, t].values()
            mse = sum(((max(0, y) if clip else y) - u)**2 for y, u in points) / len(points)
            errors.append(math.sqrt(mse))
            minima.append(min(y for y, _ in points))
        return median(errors), sum(v < -1e-8 for v in minima), min(minima)

    def compare(value, saved):
        if not math.isclose(value, float(saved), rel_tol=1e-8, abs_tol=1e-11):
            raise ValueError(f"Recomputed {value} disagrees with archive {saved}")

    for row in read(results / "terminal_comparison.csv"):
        if row["N"] == "64":
            compare(scores(row["case"], row["method"], 0.5)[0], row["rmse"])
    for row in read(paired / "grouped_snapshots.csv"):
        value, count, _ = scores(row["case"], row["variant"], float(row["time"]))
        compare(value, row["rmse_median"])
        compare(count, row["negative_runs"])
    for row in read(root / EXTRA / "projection/results/summary.csv"):
        compare(scores(row["case"], "original", float(row["t"]), True)[0], row["rmse_projected"])

    print("初值         显式 Euler       CN       原 PINN     非负 PINN    负值运行数")
    methods = ("explicit_euler", "crank_nicolson", "original", "positive")
    for case in CASES:
        values = [scores(case, m, 0.5)[0] for m in methods]
        counts = [scores(case, m, 1 / 32)[1] for m in methods[-2:]]
        print(f"{case:<11}", *(f"{v:11.4e}" for v in values), f"  {counts[0]}/3 -> {counts[1]}/3")
    raw = scores("center", "original", 1 / 32)
    clipped = scores("center", "original", 1 / 32, True)
    print(f"中央窄峰 t=1/32，最小预测值 {raw[2]:.4e}，截零前后 RMSE {raw[0]:.4e} -> {clipped[0]:.4e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("archive", "rerun"))
    parser.add_argument("directory", type=Path, nargs="?")
    args = parser.parse_args()
    if args.mode == "rerun":
        if args.directory is None or args.directory.exists():
            parser.error("rerun requires a new output directory")
        rerun(args.directory.resolve())
    check(args.directory or HERE)
