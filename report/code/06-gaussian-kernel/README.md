# Gaussian 卷积核的宽度、精度与耗时

固定 $a=0.2$、$D=0.05$、$T=0.5$，取 $f_0(x)=e^{-2x}\sin(\pi x)$ 和齐次 Dirichlet 边界。在 $N=512$ 个空间小区间上用两个 OpenMP 线程求解全部 513 个节点。截断半径为 $K=\lceil c\sqrt{2DT}\,N\rceil$，每个窗口含 $W=2K+1$ 个权重。每个覆盖倍数的误差均取终态 511 个内部节点相对解析解的 RMSE。

| 覆盖倍数 $c$ | 窗口 $W$ | 内部 RMSE | 输入已准备时的求解中位数（ms） |
| ---: | ---: | ---: | ---: |
| 1 | 231 | 3.84 × 10⁻² | 0.119 |
| 2 | 459 | 1.12 × 10⁻³ | 0.181 |
| 3 | 689 | 4.65 × 10⁻⁴ | 0.255 |
| 4 | 917 | 1.62 × 10⁻⁵ | 0.311 |
| 6 | 1375 | 1.90 × 10⁻¹⁰ | 0.439 |
| 8 | 1833 | 5.40 × 10⁻¹⁶ | 0.567 |

原图的精度来自 E3，时间来自单独的 i7-11800H 性能测量。每种配置预热后记录 9 轮批次的单次平均墙钟耗时，对 9 个均值取中位数及四分位数。整次调用另行计时，包含准备输入和求解。$c=8$ 在该正弦初值上接近双精度舍入水平，编译器与运算顺序可改变最后几位。[E3 逐点结果](../../data/original/openmp-final-20261117/raw/predictions.csv) · [E3 精度汇总](../../data/original/openmp-final-20261117/summary/kernel.csv) · [逐轮计时](../../data/original/gaussian-cost-20261118/raw/timings.csv) · [幻灯片原图](figure.png)

用于复核的 CSV 随实验保存，按上述六组配置筛选，保留原始记录的十进制精度。E3 文件覆盖每种核宽的 511 个内部节点，计时文件包含六种配置、三个阶段各九轮的 162 条记录。[逐点预测与解析解](archive/e3-predictions.csv) · [内部 RMSE](archive/e3-summary.csv) · [逐轮计时](archive/raw/timings.csv) · [耗时与内部误差汇总](archive/summary/summary.csv)

## 复现

在包含 `code/` 的目录下运行。第一条命令只需基础 R，它从 E3 逐点预测与解析解复核 RMSE，从原始批次复核耗时四分位数，然后打印结果。第二条在指定的新目录中生成 `experiment.csv` 和 `figure.pdf`；该路径已存在时会退出。

```sh
Rscript --vanilla code/06-gaussian-kernel/run.R archive
Rscript --vanilla code/06-gaussian-kernel/run.R archive tmp/kernel-archive
```

从头计算需要 R、Rcpp、RcppArmadillo、支持 C++17 和 OpenMP 的工具链。下列命令调用原始求解器，在本机重新求六组解，同时测量输入准备、已准备输入求解及完整调用。宽核检查额外比对 $c=8$ 和 $10$ 的解；允许最大点误差为 $10^{-12}$。本机耗时随硬件、线程调度与系统负载而变。[R 接口](../shared/R/gaussian_convolution.R) · [C++ 求解器](../shared/src/gaussian_convolution.cpp) · [计时脚本](../shared/scripts/08_benchmark_gaussian_cost.R)

```sh
Rscript --vanilla code/06-gaussian-kernel/run.R rerun tmp/kernel-new
```

重算输出目录须为新路径。省略路径时，入口在本实验目录的 `output/` 下按时间命名。输出中的 `raw/` 保存原始计时、数值误差和核验记录，`summary/summary.csv` 保存各阶段的汇总统计，`experiment.csv` 与 `figure.pdf` 使用本次误差及计时。
