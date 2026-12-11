# 固定两线程的反向随机游走网格开销

在 `a=0.2`、`D=0.05`、`T=0.5` 的一维主问题上，从 `x=1/2` 出发模拟 16,384 条反向吸收路径。每次调用使用两个 OpenMP 线程、16 个固定逻辑块。分别固定空间分段数 `N` 和时间步数 `n`，观察改变另一项对完整求解耗时的影响。[演示原图](figure.png)

| 固定量 | 扫描值 | 单次求解中位数（毫秒，依次对应） |
| --- | --- | --- |
| `N=64` | `n=256, 512, 1024, 2048` | 24.33，39.48，63.71，109.13 |
| `n=1024` | `N=8, 16, 32, 64, 128` | 47.57，48.00，51.45，64.54，94.25 |

原测量在 Intel Core i7-11800H 上完成。每个配置预热后进行九轮计时，逐轮轮换配置顺序。每轮将一批完整 `solve_mc` 调用的总墙钟时间除以调用次数，再从九个平均值取中位数和四分位数。计时包含 R 打包、输入校验、C++ 模拟和固定顺序归约。编译、种子准备、预热和写盘在计时区间外。同一组 `(N,n)=(64,1024)` 分别出现在两次独立扫描中，应各保留其九轮测量。[本实验配置](archive/configurations.csv) · [逐轮计时](archive/raw/timings.csv) · [存档汇总](archive/summary/summary.csv)

本目录中的 CSV 按实验配置从项目原始批次逐行摘录，保留原始顺序和数值精度。[原始批次及环境记录](../../data/original/walk-cost-20261118/README.md)

## 复现

从包含 `code/` 的目录运行下列命令。第一条只需基础 R，读取 `time_grid` 和 `space_grid` 的 81 条原始记录，复算每轮单次耗时、各配置的中位数及四分位数，并与存档汇总核对。

```sh
Rscript --vanilla code/04-walk-grid-cost/run.R archive
Rscript --vanilla code/04-walk-grid-cost/run.R archive tmp/walk-grid-archive
Rscript --vanilla code/04-walk-grid-cost/run.R rerun tmp/walk-grid-new
```

第二条另将复算表写入 `summary/summary.csv`，并在指定输出目录中生成 `figure.pdf`。图的左、右两栏分别显示固定空间网格和固定时间步数时的耗时，点为中位数，误差棒为第一至第三四分位数。

第三条只计时这两项扫描。它使用原始随机流、预热和批量校准流程。依赖 R、Rcpp、RcppArmadillo、支持 OpenMP 的 C++17 工具链及两个可用的 OpenMP 线程。重测耗时随硬件和运行环境改变。[测量脚本](../shared/scripts/06_benchmark_walk_cost.R) · [R 包装](../shared/R/random_walk.R) · [C++ 求解器](../shared/src/random_walk.cpp)

`rerun` 输出同样的图和汇总表，并将新的逐轮计时写到 `raw/timings.csv`。终端显示毫秒，CSV 中的 `median`、`Q1`、`Q3` 均以秒为单位。输出目录须是新路径。省略路径时，`rerun` 在本实验目录创建带时间戳的目录，`archive` 只打印结果。
