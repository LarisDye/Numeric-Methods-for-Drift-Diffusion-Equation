"""实验 11。按位置和种子核对未见峰预测，或在新目录中重训并评分。"""
import argparse
import csv
import math
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REGIONS = {"interpolation": (0.275, 0.425, 0.575, 0.725), "extrapolation": (0.10, 0.90)}
SEEDS = {"vanilla": (7, 17, 27), "guided": (7, 17, 27), "envelope": (7,)}
TIMES = (1 / 32, 1 / 8, 0.5)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def key(row):
    return row["coverage"], row["method"], float(row["t"])


def verify(folder):
    groups = defaultdict(list)
    for row in read(folder / "heldout_points.csv"):
        pair = (*key(row), float(row["center"]), int(row["seed"]))
        groups[pair].append(tuple(float(row[k]) for k in ("x", "reference", "prediction")))

    expected = {(region, method, t, c, s) for region, centers in REGIONS.items()
                for method, seeds in SEEDS.items() for t in TIMES for c in centers for s in seeds}
    if set(groups) != expected:
        raise ValueError("测试位置、种子或时刻与实验设置不符")

    relative = defaultdict(list)
    for row in read(folder / "heldout_by_seed.csv"):
        pair = (*key(row), float(row["center"]), int(row["seed"]))
        points = sorted(groups.pop(pair))
        if [x for x, _, _ in points] != [i / 64 for i in range(1, 64)]:
            raise ValueError(f"内部节点错误 {pair}")
        error = sum((y - ref)**2 for _, ref, y in points)
        rmse = math.sqrt(error / 63)
        ratio = math.sqrt(error / sum(ref**2 for _, ref, _ in points))
        for field, value in (("rmse", rmse), ("relative_rmse", ratio)):
            if not math.isclose(value, float(row[field]), rel_tol=1e-11, abs_tol=1e-14):
                raise ValueError(f"{field} 核对失败 {pair}")
        relative[key(row)].append(ratio)

    for row in read(folder / "heldout_summary.csv"):
        region, method, t = key(row)
        sample = relative.pop(key(row))
        med = statistics.median(sample)
        if len(sample) != int(row["n_pairs"]) or not math.isclose(med, float(row["median_relative_rmse"]), rel_tol=1e-11):
            raise ValueError(f"汇总核对失败 {key(row)}")
        if t == 0.5:
            print(f"{region:14} {method:8}  n={len(sample):2}  终态相对 RMSE 中位数 {med:.2%}")
    if groups or relative:
        raise ValueError("逐种子记录或汇总表不完整")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("archive", "rerun"))
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    if args.mode == "archive":
        if args.output is not None:
            parser.error("archive 不需要输出目录")
        verify(HERE / "results")
        return
    if args.output is None or args.output.exists():
        parser.error("rerun 需要一个尚不存在的输出目录")
    out = args.output.resolve()
    out.mkdir(parents=True)
    subprocess.run([sys.executable, "-B", HERE / "test_centers.py", "--out", out], check=True)
    subprocess.run([sys.executable, "-B", HERE / "evaluate_centers.py", out], check=True)
    verify(out)


if __name__ == "__main__":
    main()
