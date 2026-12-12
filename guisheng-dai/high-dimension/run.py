"""Run checks, a cost pilot, or the pre-specified FD/PINN comparison."""

import argparse
import csv
import hashlib
import json
import os
import platform
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

from fd_solver import run_fd
from pinn_solver import HardPINN, pde_residual, run_pinn
from problem import DECAY, T, initial, test_set


ROOT = Path(__file__).resolve().parent
GRIDS = {1: (8, 16, 32, 64), 2: (8, 16, 32), 4: (8, 16, 32), 6: (8, 16)}
SEEDS = (7, 17, 27)


def write_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def utc():
    return datetime.now(timezone.utc).isoformat()


def metadata(device, mode):
    files = ("run.py", "fd_solver.py", "pinn_solver.py", "problem.py")
    info = dict(device=str(device), mode=mode, start_utc=utc(), python=platform.python_version(),
                system=platform.platform(), torch=torch.__version__, numpy=np.__version__,
                cuda=torch.version.cuda, cpu_threads=torch.get_num_threads(),
                source_sha256={f: hashlib.sha256((ROOT / f).read_bytes()).hexdigest() for f in files})
    if device.type == "cuda":
        info.update(gpu=torch.cuda.get_device_name(device),
                    gpu_capacity_bytes=torch.cuda.get_device_properties(device).total_memory,
                    gpu_driver=subprocess.check_output(
                        ["nvidia-smi", "--query-gpu=driver_version", "--format=csv,noheader"],
                        text=True).strip())
    return info


def check(device):
    torch.manual_seed(7)
    stats = {}
    for d in GRIDS:
        z = torch.rand((13, d + 1), dtype=torch.float64, device=device) * 0.8 + 0.1
        z[:, -1] *= T
        residual = pde_residual(lambda p: initial(p[:, :-1]) * torch.exp(-DECAY*p[:, -1]), z)
        err = residual.detach().abs().max().item()
        network = HardPINN(d).to(device)
        z[:, -1] = 0
        initial_error = (network(z) - initial(z[:, :-1])).abs().max().item()
        z[:, -1] = 0.31
        faces = []
        for axis in range(d):
            for value in (0., 1.):
                face = z.clone()
                face[:, axis] = value
                faces.append(network(face).abs().max().item())
        assert max(err, initial_error, *faces) < 1e-12
        stats[f"d{d}"] = dict(residual_max=err, initial_error=initial_error, face_max=max(faces))
    nodes = (torch.arange(1, 64, dtype=torch.float64, device=device)/64)[:, None]
    _, pred = run_fd(1, 64, nodes, device, repeats=1)
    ref = initial(nodes).cpu().numpy() * np.exp(-DECAY*T)
    rmse = float(np.sqrt(np.mean((pred - ref)**2)))
    np.testing.assert_allclose(rmse, 1.58484297063557e-5, rtol=1e-8)
    stats["original_1d_node_rmse"] = rmse
    small = torch.tensor([[.23,.41],[.57,.8]], dtype=torch.float64, device=device)
    _, coarse = run_fd(2, 8, small, device, repeats=1)
    _, fine = run_fd(2, 16, small, device, repeats=1)
    truth = initial(small).cpu().numpy()*np.exp(-DECAY*T)
    assert np.linalg.norm(fine-truth) < np.linalg.norm(coarse-truth)
    _, predictions = run_pinn(2, 7, small, device, adam_steps=25, lbfgs_iters=2)
    assert all(np.isfinite(v).all() for v in predictions)
    stats["two_dimensional_pinn_smoke"] = "passed"
    return stats


def summarize(out):
    rows = []
    for path in sorted((out/"runs").glob("*.json")):
        rows.extend(json.loads(path.read_text()))
    columns = ["d", "method", "N", "seed", "stage", "relative_rmse", "rmse",
               "total_seconds", "query_seconds", "peak_bytes"]
    extra = sorted({key for row in rows for key in row} - set(columns))
    tmp = out/"summary.tmp"
    with tmp.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns+extra)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(out/"summary.csv")


def execute(out, device, method, d, cfg, pilot):
    tag = f"{method}_d{d}_{cfg}"
    record_path = out/"runs"/f"{tag}.json"
    if record_path.exists():
        return
    x, ref = test_set(d)
    test_path = out/f"test_d{d}.npz"
    if not test_path.exists():
        np.savez_compressed(test_path, points=x, reference=ref)
    points = torch.from_numpy(x).to(device)
    if method == "fd":
        row, values = run_fd(d, cfg, points, device, repeats=1 if pilot else 5)
        rows, values = [dict(row, stage="solve", N=cfg)], [values]
    else:
        rows, values = run_pinn(d, cfg, points, device,
                                adam_steps=100 if pilot else 2000, lbfgs_iters=10 if pilot else 400)
        for row in rows:
            row["seed"] = cfg
    predictions = {}
    for row, v in zip(rows, values, strict=True):
        assert v.shape == ref.shape and np.isfinite(v).all()
        error = v-ref
        row.update(d=d, method=method, rmse=float(np.sqrt(np.mean(error**2))),
                   relative_rmse=float(np.linalg.norm(error)/np.linalg.norm(ref)))
        predictions[row["stage"]] = v
    np.savez_compressed(out/"runs"/f"{tag}.npz", **predictions)
    write_json(record_path, rows)
    summarize(out)
    print(utc(), tag, [(r["stage"],round(r["relative_rmse"],7),round(r["total_seconds"],3))
                       for r in rows], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("check","pilot","full"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--device", choices=("cuda","cpu"), default="cuda")
    parser.add_argument("--dims", nargs="+", type=int, choices=tuple(GRIDS), default=list(GRIDS))
    args = parser.parse_args()
    start = time.perf_counter()
    device = torch.device(args.device)
    torch.set_num_threads(1)
    out = args.out
    (out/"runs").mkdir(parents=True, exist_ok=True)
    envpath = out/"environment.json"
    info = metadata(device, args.mode)
    if envpath.exists():
        prior = json.loads(envpath.read_text())
        for field in ("device","mode","source_sha256","torch","numpy","gpu","gpu_driver"):
            if prior.get(field) != info.get(field):
                raise ValueError(f"{field} changed; use a new results directory")
    else:
        write_json(envpath, info)
    if args.mode == "check":
        checks = check(device)
        write_json(out/"checks.json", checks)
        print(checks, flush=True)
    elif args.mode == "pilot":
        execute(out,device,"fd",6,16,True)
        execute(out,device,"pinn",6,7,True)
    else:
        for d in args.dims:
            for n in GRIDS[d]:
                execute(out,device,"fd",d,n,False)
        for seed in SEEDS:
            for d in args.dims:
                execute(out,device,"pinn",d,seed,False)
    write_json(out/"completion.json", dict(end_utc=utc(), elapsed_seconds=time.perf_counter()-start,
                                           mode=args.mode, dims=args.dims if args.mode=="full" else None))


if __name__ == "__main__":
    main()
