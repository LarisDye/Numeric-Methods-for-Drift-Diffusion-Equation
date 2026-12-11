"""Independently verify a complete run from its stored points, predictions and timings."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median

import numpy as np


GRIDS = {1: (8, 16, 32, 64), 2: (8, 16, 32), 4: (8, 16, 32), 6: (8, 16)}
SEEDS = (7, 17, 27)
STAGES = ("adam", "lbfgs")
TARGET = 0.01


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_reference(path, d):
    with np.load(path, allow_pickle=False) as data:
        points, saved = data["points"], data["reference"]
    require(points.shape == (4096, d) and points.dtype == np.float64,
            f"{path}: unexpected point count, dimension or precision")
    require(saved.shape == (4096,) and saved.dtype == np.float64, f"{path}: invalid reference")
    regenerated = np.random.Generator(np.random.PCG64(102026)).random((4096, d))
    np.testing.assert_array_equal(points, regenerated, err_msg=f"{path}: test seed 102026")

    # sin(atan(pi/2)) = pi/hypot(pi, 2). Combine all exponential factors first.
    peak = math.pi / math.hypot(math.pi, 2) * math.exp(-2 * math.atan(math.pi / 2) / math.pi)
    exponent = -2 * points.sum(axis=1) - 0.5 * (0.05 * math.pi**2 + 0.2)
    reference = np.exp(exponent) * np.sin(math.pi * points).prod(axis=1) / peak**(d - 1)
    np.testing.assert_allclose(saved, reference, rtol=2e-14, atol=0, err_msg=str(path))

    # Multilinear interpolation of this product equals the product of 1D interpolants.
    knots = np.linspace(0.0, 1.0, 17)
    profile = np.exp(-2 * knots) * np.sin(math.pi * knots)
    profile[[0, -1]] = 0
    interpolated = np.interp(points, knots, profile).prod(axis=1)
    interpolated *= math.exp(-0.5 * (0.05 * math.pi**2 + 0.2)) / peak**(d - 1)
    interpolation_error = np.linalg.norm(interpolated-reference) / np.linalg.norm(reference)
    return reference, interpolation_error


def run_key(row):
    method = row["method"]
    require(method in ("fd", "pinn"), f"Unknown method {method!r}")
    return int(row["d"]), method, int(row["N"] if method == "fd" else row["seed"]), row["stage"]


def check_timings(row):
    total = row["total_seconds"]
    require(math.isfinite(total) and 0 < row["query_seconds"] <= total, f"Invalid times: {run_key(row)}")
    if row["method"] == "fd":
        n = row["N"]
        require(row["n_steps"] == n**2 // 16 and row["nodes"] == (n+1)**row["d"],
                f"Unexpected grid or time steps: {run_key(row)}")
        require(row["repeats"] == 5 and len(row["total_seconds_repeats"]) == 5,
                f"Missing timing repeat: {run_key(row)}")
        for clock in ("total_seconds", "solve_seconds", "query_seconds"):
            times = row[clock + "_repeats"]
            require(len(times) == 5 and all(math.isfinite(t) and t > 0 for t in times),
                    f"Invalid repeats: {run_key(row)}, {clock}")
            np.testing.assert_allclose(row[clock], median(times), rtol=1e-14)
    else:
        iterations = row["lbfgs_iterations"]
        closures = row["lbfgs_closure_evaluations"]
        require(row["adam_steps"] == 2000 and
                ((iterations, closures) == (0, 0) if row["stage"] == "adam"
                 else 0 <= iterations <= 400 and closures >= 1),
                f"Unexpected training budget: {run_key(row)}")
        np.testing.assert_allclose(total, sum(row[k] for k in ("setup_seconds", "train_seconds", "query_seconds")),
                                   rtol=1e-14)


def verify(directory):
    records = {}
    with (directory / "summary.csv").open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            key = run_key(row)
            require(key not in records, f"Duplicate summary row: {key}")
            records[key] = row
    verified = {}
    interpolation_errors = {}
    tags = set()
    for d, grids in GRIDS.items():
        reference, interpolation_errors[d] = read_reference(directory / f"test_d{d}.npz", d)
        for method, configs, stages in (("fd", grids, ("solve",)), ("pinn", SEEDS, STAGES)):
            for cfg in configs:
                tag = f"{method}_d{d}_{cfg}"
                tags.add(tag)
                path = directory / "runs" / tag
                rows = json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))
                require([row["stage"] for row in rows] == list(stages), f"{tag}: incorrect stages")
                with np.load(path.with_suffix(".npz"), allow_pickle=False) as predictions:
                    require(set(predictions.files) == set(stages), f"{tag}: missing/extra prediction")
                    for row in rows:
                        stage = row["stage"]
                        key = d, method, cfg, stage
                        require(run_key(row) == key and key in records, f"{tag}: identifiers do not match")
                        for field, value in row.items():
                            expected = "" if value is None else str(value)
                            require(records[key].get(field) == expected, f"{tag}/{stage}: CSV differs in {field}")
                        values = predictions[stage]
                        require(values.shape == reference.shape and values.dtype == np.float64 and
                                np.isfinite(values).all(), f"{tag}/{stage}: invalid predictions")
                        rmse = math.sqrt(float(np.mean((values - reference)**2)))
                        relative = rmse / math.sqrt(float(np.mean(reference**2)))
                        np.testing.assert_allclose([row["rmse"], row["relative_rmse"]], [rmse, relative],
                                                   rtol=5e-11, atol=5e-15, err_msg=f"{tag}/{stage}")
                        check_timings(row)
                        verified[key] = (relative, row["total_seconds"])
    require(records.keys() == verified.keys(), "Unexpected rows in summary.csv")
    for suffix in (".npz", ".json"):
        actual = {p.stem for p in (directory / "runs").glob(f"*{suffix}")}
        require(actual == tags, f"Unexpected run files: {actual ^ tags}")
    return verified, interpolation_errors


def report(verified, interpolation_errors):
    print("已核对 4 批查询点、12 个差分配置和 12 次 PINN 训练的两个阶段。")
    print("表中误差为相对 RMSE，时间为首批查询总秒数；PINN 达标要求三个种子均 ≤1%。")
    print("| 维数 | N=16 差分 | 精修 PINN 中位 [最小,最大] | 精修/差分 | 最快达标差分 | 最快达标 PINN |")
    print("|---:|---:|---:|---:|---:|---:|")
    for d, grids in GRIDS.items():
        fd_error = verified[d, "fd", 16, "solve"][0]
        refined = [verified[d, "pinn", seed, "lbfgs"][0] for seed in SEEDS]
        fd_hits, pinn_hits = [], []
        for n in grids:
            error, seconds = verified[d, "fd", n, "solve"]
            if error <= TARGET:
                fd_hits.append((seconds, f"N={n}"))
        for stage in STAGES:
            runs = [verified[d, "pinn", seed, stage] for seed in SEEDS]
            if all(error <= TARGET for error, _ in runs):
                pinn_hits.append((median(t for _, t in runs), stage))
        cells = []
        for hits in (fd_hits, pinn_hits):
            if hits:
                seconds, name = min(hits)
                cells.append(f"{name}, {seconds:.4g} s")
            else:
                cells.append("本预算未达标")
        ratio = median(refined) / fd_error
        print(f"| {d} | {fd_error:.4%} | {median(refined):.4%} [{min(refined):.4%}, {max(refined):.4%}]"
              f" | {ratio:.4g} | {cells[0]} | {cells[1]} |")
    print()
    print("后验诊断：将 N=16 网格的终态解析值插值到同一批查询点，相对 RMSE 为 "
          + "，".join(f"{d} 维 {err:.5%}" for d, err in interpolation_errors.items()) + "。")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path, help="Complete output directory from run.py full")
    args = parser.parse_args()
    report(*verify(args.results))
