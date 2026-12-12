"""复核或重跑报告第 5.2 节的一维 PINN 对照。"""

import argparse
import ast
import csv
import math
from pathlib import Path
from statistics import median
import struct
import subprocess
import sys
import zipfile

HERE = Path(__file__).resolve().parent
SEEDS = (7, 17, 27)
PLANS = [
    ("soft", "adam_baseline", "软约束，Adam"),
    ("hard", "adam_baseline", "硬约束，Adam"),
    ("hard", "adam_continued", "硬约束，继续 Adam"),
    ("hard", "adam_then_lbfgs", "硬约束，Adam 后用 L-BFGS"),
]


def terminal(data, name):
    """仅读取本实验的 NPY 1.0 双精度矩阵。末行每隔 4 点取一个内部值。"""
    raw = data.read(name + ".npy")
    if raw[:8] != b"\x93NUMPY\x01\x00":
        raise ValueError(f"{name} 的 NPY 格式与归档不同")
    offset = 10 + int.from_bytes(raw[8:10], "little")
    header = ast.literal_eval(raw[10:offset].decode("ascii").strip())
    if header != {"descr": "<f8", "fortran_order": False, "shape": (41, 257)}:
        raise ValueError(f"{name} 的数据类型或网格与归档不同")
    return struct.unpack("<257d", raw[offset + 40 * 257 * 8:])[4:-1:4]


def verify(folder):
    with (folder / "metrics.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    by_key = {(r["constraint"], int(r["seed"]), r["stage"]): r for r in rows}
    if len(rows) != 18 or len(by_key) != 18:
        raise ValueError("应有 2 种约束、3 个种子和 3 个训练阶段的记录")
    xs = [i / 64 for i in range(1, 64)]
    exact = [math.exp(-2*x - (0.05*math.pi**2 + 0.2)*0.5) * math.sin(math.pi*x) for x in xs]
    with zipfile.ZipFile(folder / "spacetime_predictions.npz") as data:
        for (constraint, seed, stage), row in by_key.items():
            pred = terminal(data, f"{constraint}_{seed}_{stage}")
            rmse = math.sqrt(sum((p-y)**2 for p, y in zip(pred, exact)) / 63)
            seconds = float(row["baseline_train_seconds"]) + float(row["extra_train_seconds"])
            if not (math.isclose(rmse, float(row["terminal_rmse"]), abs_tol=1e-12)
                    and seconds > 0 and math.isclose(seconds, float(row["train_seconds"]))):
                raise ValueError(f"误差或计时不一致：{constraint}, {seed}, {stage}")
    counts = []
    for seed in SEEDS:
        extra = int(by_key["hard", seed, "adam_then_lbfgs"]["extra_gradient_evaluations"])
        if extra != int(by_key["hard", seed, "adam_continued"]["extra_gradient_evaluations"]):
            raise ValueError(f"种子 {seed} 的追加梯度次数不匹配")
        counts.append(extra)
    print("训练方案\t终态 RMSE\t累计训练耗时（秒）")
    for constraint, stage, name in PLANS:
        group = [by_key[constraint, seed, stage] for seed in SEEDS]
        error = median(float(r["terminal_rmse"]) for r in group)
        seconds = median(float(r["train_seconds"]) for r in group)
        print(f"{name}\t{error:.2e}\t{seconds:.2f}")
    boundary = median(float(by_key["soft", seed, "adam_baseline"]["boundary_max_error"])
                      for seed in SEEDS)
    print(f"软约束 Adam 的边界最大绝对误差中位数 {boundary:.2e}")
    print("硬约束追加梯度次数", dict(zip(SEEDS, counts)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["archive", "rerun"])
    parser.add_argument("folder", type=Path, nargs="?")
    args = parser.parse_args()
    if args.mode == "rerun":
        if not args.folder or args.folder.exists():
            parser.error("rerun 需要一个尚不存在的输出目录")
        args.folder.mkdir(parents=True)
        subprocess.run([sys.executable, "-B", HERE / "scripts/run_experiments.py",
                        "--output", args.folder], check=True)
    verify(args.folder or HERE / "results")
