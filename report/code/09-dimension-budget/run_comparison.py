"""Recompute the full-grid Euler / Gaussian convolution / PINN comparison."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
from time import perf_counter

# A fresh interpreter per configuration makes peak RSS comparable across methods.
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "high-dimension"
sys.path.insert(0, str(BASE))
from convolution_solver import run_convolution
from fd_solver import run_fd
from pinn_solver import run_pinn
from problem import test_set
from run import metadata, summarize, utc, write_json

GRIDS = {1: (8, 16, 32, 64), 2: (8, 16, 32), 4: (8, 16, 32), 6: (8, 16, 20)}
SEEDS = (7, 17, 27)


def preflight(device):
    """Reject oversized grids before allocating any model or solution arrays."""
    largest = max(16 * (n + 1)**d for d, ns in GRIDS.items() for n in ns)
    updates = max(math.ceil(n**2 / 16) * (n - 1)**d for d, ns in GRIDS.items() for n in ns)
    if largest > 2 * 2**30 or updates > 1_500_000_000:
        raise ValueError("Grid exceeds the two-buffer or update budget")
    if device.type == "cuda" and torch.cuda.mem_get_info(device)[0] < 4 * 2**30:
        raise RuntimeError("This run requires at least 4 GiB free on the GPU")
    print(f"Maximum two-grid storage {largest/2**30:.3f} GiB, {updates:,} Euler updates per solve",
          flush=True)


def measure(out, device, method, d, cfg, pilot):
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    with np.load(out / f"test_d{d}.npz", allow_pickle=False) as data:
        points = torch.from_numpy(data["points"]).to(device)
    if method == "pinn":
        rows, predictions = run_pinn(d, cfg, points, device,
                                     adam_steps=100 if pilot else 2000,
                                     lbfgs_iters=10 if pilot else 400)
        for row in rows:
            row["seed"] = cfg
    else:
        solver = {"fd": run_fd, "conv": run_convolution}[method]
        row, prediction = solver(d, cfg, points, device, repeats=1 if pilot else 5)
        rows = [dict(row, N=cfg, stage="solve")]
        predictions = [prediction]

    # On CPU this is the peak of the whole job, including both PINN stages.
    if device.type == "cpu":
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform.startswith("linux"):
            peak *= 1024
        elif sys.platform != "darwin":
            raise RuntimeError("Peak RSS measurement supports Linux and macOS")
        for row in rows:
            row["peak_bytes"] = peak

    with np.load(out / f"test_d{d}.npz", allow_pickle=False) as data:
        reference = data["reference"]
    values = {}
    for row, predicted in zip(rows, predictions, strict=True):
        if predicted.shape != reference.shape or not np.isfinite(predicted).all():
            raise ValueError("Invalid prediction")
        error = predicted - reference
        row.update(method=method, d=d, rmse=float(np.sqrt(np.mean(error**2))),
                   relative_rmse=float(np.linalg.norm(error) / np.linalg.norm(reference)),
                   memory_kind="peak_rss" if device.type == "cpu" else "cuda_allocated")
        values[row["stage"]] = predicted
    tag = out / "runs" / f"{method}_d{d}_{cfg}"
    np.savez_compressed(tag.with_suffix(".npz"), **values)
    write_json(tag.with_suffix(".json"), rows)
    print(tag.name, " / ".join(f"{r['stage']} {r['relative_rmse']:.4%}, "
                              f"{r['total_seconds']:.5g} s, {r['peak_bytes']/2**20:.2f} MiB"
                              for r in rows), flush=True)


def run(out, device, pilot):
    preflight(device)
    started = perf_counter()
    info = metadata(device, "pilot" if pilot else "full")
    for filename in ("run_comparison.py", "convolution_solver.py"):
        info["source_sha256"][filename] = hashlib.sha256((HERE / filename).read_bytes()).hexdigest()
    info["machine"] = platform.machine()
    info["cpu_threads"] = 1
    info["memory_kind"] = "peak_rss" if device.type == "cpu" else "cuda_allocated"
    info["grids"] = {str(d): list(ns) for d, ns in GRIDS.items()}
    if sys.platform == "darwin":
        hardware = subprocess.check_output(["system_profiler", "SPHardwareDataType", "-json"], text=True)
        info["cpu"] = json.loads(hardware)["SPHardwareDataType"][0].get("chip_type", info["machine"])
    out.mkdir(parents=True, exist_ok=True)
    (out / "runs").mkdir(exist_ok=True)
    envfile = out / "environment.json"
    if envfile.exists():
        old = json.loads(envfile.read_text())
        for key in info.keys() | old.keys():
            if key != "start_utc" and old.get(key) != info.get(key):
                raise ValueError(f"Changed {key}, use a fresh output directory")
        if (out / "completion.json").is_file():
            raise FileExistsError("Completed run, use a fresh output directory")
    else:
        if any((out / "runs").iterdir()):
            raise FileExistsError("Missing environment for existing results")
        write_json(envfile, info)

    grids = {6: (16,)} if pilot else GRIDS
    jobs = []
    for d, ns in grids.items():
        points, reference = test_set(d)
        test = out / f"test_d{d}.npz"
        if test.exists():
            with np.load(test, allow_pickle=False) as saved:
                np.testing.assert_array_equal(saved["points"], points)
                np.testing.assert_array_equal(saved["reference"], reference)
        else:
            np.savez_compressed(test, points=points, reference=reference)
        for n in ns:
            jobs.extend([("fd", d, n), ("conv", d, n)])
    for seed in SEEDS[:1] if pilot else SEEDS:
        jobs.extend(("pinn", d, seed) for d in grids)

    for method, d, cfg in jobs:
        record = out / "runs" / f"{method}_d{d}_{cfg}"
        if not (record.with_suffix(".json").exists() and record.with_suffix(".npz").exists()):
            subprocess.run([sys.executable, str(Path(__file__).resolve()), info["mode"], str(out),
                            "--device", str(device), "--worker", method, str(d), str(cfg)], check=True)
        summarize(out)
    write_json(out / "completion.json", dict(end_utc=utc(), mode=info["mode"],
                                           elapsed_seconds=perf_counter()-started,
                                           completed_jobs=len(jobs)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["pilot", "full"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--device", choices=["cpu", "cuda"], required=True)
    parser.add_argument("--worker", nargs=3, help=argparse.SUPPRESS)
    args = parser.parse_args()
    target = torch.device(args.device)
    if args.worker:
        method, d, cfg = args.worker
        measure(args.out, target, method, int(d), int(cfg), args.mode == "pilot")
    else:
        run(args.out, target, args.mode == "pilot")
