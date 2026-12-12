# What survives the barrier?

This archive preserves the seven-node comparison and figures prepared for the earlier English draft. Its table and figure numbers refer to that draft. The [project README](../../../README.md) describes the current submission and experiments.

## Reproduce the one-dimensional comparison

Run these commands from the repository root with Python 3.10 or newer and base R on the executable path. Keep both contributors’ historical directories in place. The scripts resolve inputs relative to their own location and write only to this archive.

```sh
python3 guisheng-dai/archive/english-report/benchmark.py
```

The script evaluates the project's R reference walk and reflected convolution, reads the archived grid and network predictions, and scores all four families at the same seven locations. It checks the walk's discrete expectation against explicit Euler, prints every row of Table 1, and writes [the 105 individual predictions](data/benchmark.csv). The three deterministic grid schemes and the convolution each contribute seven predictions. The walk contributes eight batches of seven, and the PINN contributes three seeds of seven. For repeated methods, compute one spatial RMSE per run before taking the median and range. The `mc_standard_error` column estimates sampling uncertainty at one point within one batch.

## Rebuild the figures

Both [boundary paths](figures/boundary_paths.pdf) and the [dimension comparison](figures/dimension_tradeoff.pdf) are included. To redraw them on a CPU, install NumPy and Matplotlib and run the plotting script from the repository root.

```sh
python3 -m pip install numpy matplotlib
python3 guisheng-dai/archive/english-report/make_figures.py
```

The plotting script propagates the unrestricted and absorbed discrete probability masses for [Figure 1](figures/boundary_paths.pdf). It also prints the two event probabilities, the mass of returning paths, and the payoffs obtained by checking the endpoint or the whole path. [Figure 2](figures/dimension_tradeoff.pdf) reads the measured GPU errors and memory from the formal run. Its memory values are PyTorch peak allocated bytes converted to MiB.

## Evidence for the other comparisons

| Paper result | Input and verification |
| --- | --- |
| Table 1, shared nodes | [Grid predictions](../../../zhengxuan_gu/method_3_finite_difference/results/terminal_profiles.csv), [PINN predictions by seed](../../../zhengxuan_gu/initial_function_comparison/results/pinn/profiles.csv), and [the new benchmark script](benchmark.py) |
| Sampling noise and kernel truncation | [30-run walk results](../../results/openmp-final-20261117/summary/mc.csv) and [kernel-width sweep](../../results/openmp-final-20261117/summary/kernel.csv) |
| Table 2, changed payoffs | [63-point RMSE and seed ranges](../../../zhengxuan_gu/initial_function_comparison/results/terminal_comparison.csv), [independent reference checks](../../../zhengxuan_gu/initial_function_comparison/results/reference/checks.csv), and [profile definitions](../../../zhengxuan_gu/initial_function_comparison/README.md) |
| Error cancellation and training budget | [Time-step refinement](../../../zhengxuan_gu/method_3_finite_difference/results/time_refinement.csv) and [1D training metrics and stopping reasons](../../../zhengxuan_gu/method_4_pinn/results/metrics.csv) |
| CPU scaling | [Random-walk timings](../../results/walk-cost-20261118/summary/summary.csv) and [convolution timings](../../results/gaussian-cost-20261118/summary/summary.csv) |
| Figure 2 and Table 3 | [All GPU configurations](../../high-dimension/results/formal/summary.csv), [per-run predictions](../../high-dimension/results/formal/runs/), [error and target checks](../../high-dimension/results/formal/verification.txt), and [execution environment](../../high-dimension/results/formal/environment.json) |

The Windows CPU records cover the R/C++ implementations, the Apple M3 records cover the one-dimensional grid and neural experiments, and the A100 experiment compares its two methods on the same device. A per-query forward pass uses an already fitted model. The reported first-batch GPU totals include fitting or solving from the initial data.

To repeat the full solver runs, use the [R/C++ run instructions](../../README.md), [finite-difference experiments](../../../zhengxuan_gu/method_3_finite_difference/README.md), [original PINN experiments](../../../zhengxuan_gu/method_4_pinn/README.md), [payoff experiments](../../../zhengxuan_gu/initial_function_comparison/README.md), and [dimension sweep instructions](../../high-dimension/README.md). The sweep used Python 3.12.3, PyTorch 2.8.0 with CUDA 12.8, NumPy 2.3.2, and one NVIDIA A100 PCIe 40 GB. Its recorded duration was 819 seconds. The short reproduction commands above use existing one-dimensional predictions and GPU records.
