# 固定随机游走任务的串行与 OpenMP 加速

沿用一维主问题，固定 `N=64`、`n=512`、`T=0.5`，从 `x=1/2` 出发模拟 65,536 条路径。串行基线从同一 C++ 源文件移除 OpenMP 编译插件；各版本均使用相同 R 包装、16 个逻辑块、轮内相同随机流和归约顺序。每轮核对估计值、标准误、未触边路径数及实际总步数。计时表中的 `alive` 是回溯完 `n` 步始终未碰到端点的路径条数，`sum_steps` 是所有路径实际走过的步数之和，包含触边前及触边当步。[演示原图](figure.png)

| 版本 | 单次求解中位数（毫秒） | 相对串行加速比 |
| --- | ---: | ---: |
| 串行，关闭 OpenMP | 311.58 | 1.00 |
| OpenMP，1 线程 | 305.69 | 1.02 |
| OpenMP，2 线程 | 154.12 | 2.02 |
| OpenMP，4 线程 | 80.94 | 3.85 |
| OpenMP，8 线程 | 50.42 | 6.18 |

原机为 Intel Core i7-11800H，8 个物理核、16 个逻辑核。预热后轮换配置顺序，各自执行九轮批量计时。先将每轮完整求解调用的总墙钟时间除以调用次数，再取九个平均值的中位数。加速比为串行中位数除以该配置中位数，8 线程效率为 `6.1792/8 ≈ 77.2%`。计时包括 R 包装、输入校验、C++ 模拟和结果归约。编译、随机流准备、预热与写盘在计时区间外。[本实验配置](archive/configurations.csv) · [逐轮计时](archive/raw/timings.csv) · [存档汇总](archive/summary/summary.csv)

本目录中的 CSV 按实验配置从项目原始批次逐行摘录，保留原始顺序和数值精度。[原始批次及环境记录](../../data/original/walk-cost-20261118/README.md)

## 复现

从包含 `code/` 的目录运行。第一条只需基础 R，读取 `parallel` 的 45 条原始记录，确认每轮各版本使用相同路径所得的统计量一致，复算各版本耗时的中位数和四分位数、加速比与效率，并与存档汇总核对。

```sh
Rscript --vanilla code/05-walk-parallel/run.R archive
Rscript --vanilla code/05-walk-parallel/run.R archive tmp/walk-parallel-archive
Rscript --vanilla code/05-walk-parallel/run.R rerun tmp/walk-parallel-new
```

第二条另将复算表写入 `summary/summary.csv`，并在指定输出目录中生成 `figure.pdf`。左栏柱高为各版本求解耗时中位数，误差棒为第一至第三四分位数。右栏对照实测与理想加速比。

第三条只重测串行及 OpenMP 的 1、2、4、8 线程配置。依赖 R、Rcpp、RcppArmadillo、支持 OpenMP 的 C++17 工具链，运行时需允许创建八线程组。脚本验证串行版本关闭 OpenMP，并在并行区内测量实际线程数。不同设备的耗时与加速比可有所变化。[测量脚本](../shared/scripts/06_benchmark_walk_cost.R) · [R 包装](../shared/R/random_walk.R) · [C++ 求解器](../shared/src/random_walk.cpp)

`rerun` 输出同样的图和汇总表，并将新的逐轮计时写到 `raw/timings.csv`。终端显示毫秒，CSV 中的 `median`、`Q1`、`Q3` 均以秒为单位，`efficiency` 为加速比除以线程数。输出目录须是新路径。省略路径时，`rerun` 在本实验目录创建带时间戳的目录，`archive` 只打印结果。
