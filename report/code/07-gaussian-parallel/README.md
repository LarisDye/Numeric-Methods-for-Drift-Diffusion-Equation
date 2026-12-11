# Gaussian 卷积整条曲线的并行加速

取 $a=0.2$、$D=0.05$、$T=0.5$，初值为 $e^{-2x}\sin(\pi x)$，区间两端为零。核覆盖倍数固定为 $c=6$。在每一种网格上求解全部 $N+1$ 个节点，只改变 OpenMP 线程数。输出点静态分配给线程，点内内积顺序保持一致。求解加速比 $S_p=T_1/T_p$ 的基线取同一程序在同一网格上的单线程中位数。

| 线程数 | $N=512$ 求解（ms） | $N=512$ 加速比 | $N=8192$ 求解（ms） | $N=8192$ 加速比 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.704 | 1.00 | 173.954 | 1.00 |
| 2 | 0.444 | 1.58 | 91.422 | 1.90 |
| 4 | 0.287 | 2.45 | 46.463 | 3.74 |
| 8 | 0.239 | 2.95 | 24.823 | 7.01 |

上述中位数只计已准备输入后的求解。小网格有 513 个点，窗口宽 1375；大网格有 8193 个点，窗口宽 21983，足以使更多线程持续工作。若计入输入准备，大网格的 8 线程完整调用由 172.503 ms 减至 27.182 ms，加速 6.35 倍。两类耗时使用独立计时批次。原机为 Intel i7-11800H，8 个物理核，BLAS 使用单线程；各配置预热后取 9 轮批均值的中位数，误差棒为四分位区间。[原始计时与硬件说明](../../data/original/gaussian-cost-20261118/README.txt) · [逐轮计时](../../data/original/gaussian-cost-20261118/raw/timings.csv) · [幻灯片原图](figure.png)

本实验随附八种配置的计时与汇总，保留原始 CSV 数值。每种配置在准备、求解和完整调用三个阶段各记录九轮，共 216 条计时记录。[逐轮计时](archive/raw/timings.csv) · [配置、线程核验与耗时汇总](archive/summary/summary.csv)

## 复现

在包含 `code/` 的目录下运行。第一条命令仅用基础 R，从原始批次核对三个阶段的耗时统计，检查实际线程数和输出一致性记录，再计算两种网格的加速比。第二条在指定的新目录中输出数据表 `experiment.csv` 和图 `figure.pdf`；该路径已存在时会退出。

```sh
Rscript --vanilla code/07-gaussian-parallel/run.R archive
Rscript --vanilla code/07-gaussian-parallel/run.R archive tmp/parallel-archive
```

在具有 R、Rcpp、RcppArmadillo 和支持 OpenMP 的 C++17 工具链的机器上，运行下列命令重新测量这八个配置。它在每种线程数下检查实际线程组大小、端点残差及相对串行结果的逐点一致性，然后单独测量准备输入、求解和完整调用。请用本机同一次实验中单线程与多线程各自的中位数计算加速比。[R 接口](../shared/R/gaussian_convolution.R) · [C++ 求解器](../shared/src/gaussian_convolution.cpp) · [计时脚本](../shared/scripts/08_benchmark_gaussian_cost.R)

```sh
Rscript --vanilla code/07-gaussian-parallel/run.R rerun tmp/parallel-new
```

重算输出目录须为新路径。省略路径时自动写入本实验目录 `output/` 下的时间戳子目录。原始数据和校验结果位于 `raw/`，机器与实际线程组信息位于 `environment.txt` 和 `compiler_and_teams.txt`，`summary/summary.csv`、`experiment.csv` 和 `figure.pdf` 可直接复核本机结果。
