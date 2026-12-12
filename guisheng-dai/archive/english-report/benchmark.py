"""Rebuild the seven-node comparison with Python 3 and base R.

In this directory, run `python3 benchmark.py`. The archived
finite-difference and PINN predictions supply those methods' terminal values.
R runs the repository's serial random-walk and Gaussian reference kernels.
No training, package installation, GPU, or timing comparison is involved.
"""

import csv
import io
import math
from pathlib import Path
import statistics
import subprocess


ARCHIVE = Path(__file__).resolve().parent
ROOT = ARCHIVE.parents[2]
RESULT = ARCHIVE / "data/benchmark.csv"
FD_PROFILES = ROOT / "zhengxuan_gu/method_3_finite_difference/results/terminal_profiles.csv"
PINN_PROFILES = ROOT / "zhengxuan_gu/initial_function_comparison/results/pinn/profiles.csv"
N, STEPS = 64, 256
TIME, DRIFT, DIFFUSION = 0.5, 0.2, 0.05
NODES = tuple(range(8, N, 8))
PATHS, BATCHES, MASTER_SEED = 2048, 8, 1847
KERNEL_WIDTH = 4  # nominal half-width in standard deviations
FD_METHODS = ("explicit_euler", "implicit_euler", "crank_nicolson")


def reference(x):
    decay = DIFFUSION * math.pi**2 + DRIFT**2 / (4 * DIFFUSION)
    return math.exp(-DRIFT * x / (2 * DIFFUSION) - decay * TIME) * math.sin(math.pi * x)


def record(method, run, x, prediction, source, se=""):
    truth = reference(x)
    return dict(method=method, run=run, x=x, t=TIME, reference=truth,
                prediction=prediction, error=prediction - truth, mc_standard_error=se,
                N="" if method == "pinn" else N,
                n=STEPS if method in (*FD_METHODS, "random_walk") else "",
                paths_per_node=PATHS if method == "random_walk" else "",
                kernel_width_sd=KERNEL_WIDTH if method == "gaussian" else "", source=source)


def get_archived_rows():
    rows = []
    query = {j / N for j in NODES}
    with FD_PROFILES.open() as f:
        for row in csv.DictReader(f):
            x = float(row["x"])
            if int(row["N"]) == N and int(row["n"]) == STEPS and x in query:
                if abs(float(row["exact"]) - reference(x)) > 2e-14:
                    raise ValueError("The selected FD file uses a different reference")
                rows.append(record(row["method"], "fixed", x, float(row["prediction"]),
                                   "archived_fd_profile"))
    with PINN_PROFILES.open() as f:
        for row in csv.DictReader(f):
            x = float(row["x"])
            if row["case"] == "baseline" and float(row["t"]) == TIME and x in query:
                rows.append(record("pinn", row["seed"], x, float(row["prediction"]),
                                   "archived_pinn_profile"))
    return rows


# The R reference convolution takes prepared arrays. Construct the same raw
# Gaussian weights and drift factors as guisheng-dai/src/gaussian_convolution.cpp.
# The sum deliberately retains the excluded tail. No kernel renormalization.
RUN_R = """
source("R/problem.R")
source("R/rng.R")
source("R/random_walk.R")
source("R/gaussian_convolution.R")
args <- as.numeric(commandArgs(trailingOnly=TRUE))
N <- args[1]; n <- args[2]; T <- args[3]; a <- args[4]; D <- args[5]
M <- args[6]; batches <- args[7]; master <- args[8]; width <- args[9]
nodes <- args[-seq_len(9)]
ctx <- make_problem(N, n, "main", a, D, T)
h <- ctx$h
beta <- a/(2*D)
sigma <- sqrt(2*D*T)
K <- ceiling(width*sigma/h)
weights <- dnorm((-K:K)*h, sd=sigma)*h
padded <- odd_extension(exp(beta*ctx$x)*ctx$f, (-K):(N+K))
scale <- exp(-beta*ctx$x - a^2*T/(4*D))
conv <- gaussian_block_r(padded, weights, scale, nodes)

# One separate L'Ecuyer stream for each node in each replicate.
streams <- new_seed_manager(master)$get("report", batches*length(nodes))
discrete <- discrete_reference(ctx)$mean[nodes+1L]
out <- list(data.frame(method="gaussian", run="fixed", j=nodes,
                       prediction=conv, se=NA_real_, chain_mean=discrete))
for (b in seq_len(batches)) {
  for (k in seq_along(nodes)) {
    .Random.seed <- streams[[(b-1L)*length(nodes)+k]]$state
    sample <- walk_block_r(ctx$f, nodes[k], n, ctx$probs, M)
    value <- sample[["sum_y"]]/M
    se <- sqrt(max(0, sample[["sum_y2"]] - M*value^2)/((M-1)*M))
    out[[length(out)+1L]] <- data.frame(method="random_walk", run=b, j=nodes[k],
                                        prediction=value, se=se, chain_mean=discrete[k])
  }
}
options(digits=17)
write.csv(do.call(rbind,out), stdout(), row.names=FALSE, na="")
"""


def run_r(explicit):
    args = [N, STEPS, TIME, DRIFT, DIFFUSION, PATHS, BATCHES, MASTER_SEED, KERNEL_WIDTH, *NODES]
    result = subprocess.run(["Rscript", "--vanilla", "-", *map(str, args)], input=RUN_R,
                            text=True, stdout=subprocess.PIPE, check=True, cwd=ROOT / "guisheng-dai")
    rows = []
    for row in csv.DictReader(io.StringIO(result.stdout)):
        x = int(row["j"]) / N
        if abs(float(row["chain_mean"]) - explicit[x]) > 2e-13:
            raise ValueError("Discrete walk expectation disagrees with the archived explicit Euler solution")
        se = float(row["se"]) if row["se"] else ""
        rows.append(record(row["method"], row["run"], x, float(row["prediction"]), "local_R_reference", se))
    return rows


def main():
    rows = get_archived_rows()
    rows.extend(run_r({r["x"]: r["prediction"] for r in rows if r["method"] == "explicit_euler"}))
    expected_runs = {method: {"fixed"} for method in (*FD_METHODS, "gaussian")}
    expected_runs["pinn"] = {"7", "17", "27"}
    expected_runs["random_walk"] = {str(b) for b in range(1, BATCHES + 1)}
    expected_keys = {(m, r, j / N) for m, runs in expected_runs.items() for r in runs for j in NODES}
    keys = {(r["method"], r["run"], r["x"]) for r in rows}
    if keys != expected_keys or len(keys) != len(rows):
        raise ValueError("Incomplete or duplicate common-node data")
    RESULT.parent.mkdir(exist_ok=True)
    with RESULT.open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Seven-node RMSE, median [min, max] over runs")
    for method, runs in expected_runs.items():
        rmses = [math.sqrt(statistics.mean(r["error"]**2 for r in rows
                                          if r["method"] == method and r["run"] == run))
                 for run in sorted(runs)]
        print(f"{method:16s} {statistics.median(rmses):.6g} [{min(rmses):.6g}, {max(rmses):.6g}]")


if __name__ == "__main__":
    main()
