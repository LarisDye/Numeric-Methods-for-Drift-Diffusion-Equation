"""Measure or verify the CPU PINN rows of the seven-node terminal benchmark."""
import argparse
import csv
import json
import math
from pathlib import Path
import os
import platform
from statistics import median
import subprocess
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
SEEDS = (7, 17, 27)
BUDGETS = {"adam250": (250, 0), "refined": (2000, 400)}
TARGETS = (1e-2, 1e-4, 1e-6, 1e-8)
NODES = tuple(i / 8 for i in range(1, 8))


def rmse(predictions):
    truth = [math.exp(-2*x - (0.05*math.pi**2 + 0.2)*0.5) * math.sin(math.pi*x)
             for x in NODES]
    return math.sqrt(sum((value - exact)**2 for value, exact in zip(predictions, truth)) / len(truth))


def worker(budget, seed):
    import resource
    import torch

    sys.path.insert(0, str(HERE.parent / "baselines" / "pinn"))
    from pinn import Problem, TrainConfig, train_model

    adam, lbfgs = BUDGETS[budget]
    torch.set_num_interop_threads(1)
    t0 = perf_counter()
    config = TrainConfig(seed=seed, steps=adam, lbfgs_iterations=lbfgs, threads=1)
    model, history, timing = train_model(Problem(), config)
    t1 = perf_counter()
    with torch.inference_mode():
        coordinates = torch.tensor([(x, 0.5) for x in NODES], dtype=torch.float64)
        predictions = model(coordinates).flatten().tolist()
    end = perf_counter()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform.startswith("linux"):
        rss *= 1024
    elif sys.platform != "darwin":
        raise RuntimeError("Peak RSS units are supported on Linux and macOS.")
    row = dict(budget=budget, seed=seed, adam_steps=adam,
               lbfgs_iterations=timing.get("lbfgs_iterations_completed", 0),
               lbfgs_evaluations=timing.get("lbfgs_gradient_evaluations", 0),
               setup_train_s=t1-t0, first_query_s=end-t1, total_s=end-t0,
               peak_rss_mib=rss / 2**20, rmse=rmse(predictions),
               python_version=platform.python_version(), torch_version=torch.__version__,
               system=platform.platform())
    row.update({f"u_{i}": value for i, value in enumerate(predictions, start=1)})
    print(json.dumps(row))


def check(rows):
    keys = {(r["budget"], int(r["seed"])) for r in rows}
    if len(rows) != len(BUDGETS)*len(SEEDS) or keys != {(b,s) for b in BUDGETS for s in SEEDS}:
        raise ValueError("Incomplete or duplicate PINN runs")
    for r in rows:
        adam, lbfgs = BUDGETS[r["budget"]]
        if int(r["adam_steps"]) != adam or not 0 <= int(r["lbfgs_iterations"]) <= lbfgs:
            raise ValueError("Unexpected optimizer budget")
        pred = [float(r[f"u_{i}"]) for i in range(1, 8)]
        if not math.isclose(rmse(pred), float(r["rmse"]), rel_tol=1e-12):
            raise ValueError("RMSE disagrees with saved predictions")
        total = float(r["setup_train_s"]) + float(r["first_query_s"])
        rss = float(r["peak_rss_mib"])
        if (not math.isclose(total, float(r["total_s"]), rel_tol=1e-12)
                or total <= 0 or not math.isfinite(rss) or rss <= 0):
            raise ValueError("Invalid time or peak memory")
    for budget in BUDGETS:
        subset = [r for r in rows if r["budget"] == budget]
        worst = max(float(r["rmse"]) for r in subset)
        passed = ", ".join(f"{target:g}" for target in TARGETS if worst <= target)
        print(f"{budget}: max-seed RMSE {worst:.6g}, passed {passed or 'none'}, "
              f"median first batch {median(float(r['total_s']) for r in subset):.5g} s, "
              f"median peak RSS {median(float(r['peak_rss_mib']) for r in subset):.2f} MiB")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="cmd", required=True)
    commands.add_parser("archive")
    commands.add_parser("rerun").add_argument("new_directory", type=Path)
    child = commands.add_parser("worker")
    child.add_argument("budget", choices=BUDGETS)
    child.add_argument("seed", type=int, choices=SEEDS)
    args = parser.parse_args()
    if args.cmd == "worker":
        worker(args.budget, args.seed)
    elif args.cmd == "archive":
        with (HERE / "pinn_results.csv").open(newline="") as stream:
            check(list(csv.DictReader(stream)))
    else:
        args.new_directory.mkdir(parents=True, exist_ok=False)
        rows = []
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="1",
                   OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1")
        for seed in SEEDS:
            for budget in BUDGETS:
                run = subprocess.run([sys.executable, str(Path(__file__).resolve()), "worker",
                                      budget, str(seed)], env=env, check=True, stdout=subprocess.PIPE,
                                     text=True)
                rows.append(json.loads(run.stdout))
                print(f"Finished {budget}, seed {seed}", flush=True)
        check(rows)
        with (args.new_directory / "pinn_results.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
