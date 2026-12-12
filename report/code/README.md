# 漂移扩散方程的数值实验

[提交材料说明](../README.md) · [完整复现命令](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation#report-reproduction) · [论文 PDF](../report.pdf) · [LaTeX 源码](../report.tex) · [团队展示](../slides.pdf) · [游走与卷积分稿](../presentation/slides.pdf)

每个实验目录包含运行入口、README 和本实验的归档数据。复制整个 `code/` 即可核验或重新计算。下文命令从 `report/` 执行。全部 14 项的归档核验只需基础 R、Python 3.12 和 NumPy，无需 GPU。

## 论文表 1 的实验编号

实验 1 至 7 的目录编号与论文相同，下面的页码对应 25 页的游走与卷积分稿。实验 9、10、11 和 14 由顾正煊完成，目录名中的 `exp` 后跟论文编号。其他目录保留原名。

| 实验 | 幻灯片 | 主要输出 |
|---|---:|---|
| [01　小网格正确性检验](01-walk-check/README.md) | 12 | R 与 C++ 的路径统计量一致性、十批均值的标准化偏差 |
| [02　路径数与抽样误差](02-walk-samples/README.md) | 13 | 两个网格、四种路径预算下相对离散解和解析解的 RMSE |
| [03　网格加密与总误差](03-walk-grid/README.md) | 14 | 固定 4096 条路径时三个网格的离散偏差和总 RMSE |
| [04　时间和空间网格的开销](04-walk-grid-cost/README.md) | 15 | 两个独立扫描的完整单点求解耗时 |
| [05　随机游走串并行比较](05-walk-parallel/README.md) | 16 | 相同路径下，独立串行编译与 OpenMP 1、2、4、8 线程的耗时、加速比 |
| [06　卷积核宽度](06-gaussian-kernel/README.md) | 23 | 六个核宽的内部节点 RMSE、求解耗时及准备加求解的耗时 |
| [07　卷积整曲线并行加速](07-gaussian-parallel/README.md) | 24 | 513 点和 8193 点两种规模的纯求解与完整调用加速比 |

| 论文实验 | 位置 | 目录与复现说明 |
|---|---|---|
| 8　六维显存对照 | 5.1 节 | [high-dimension](high-dimension/README.md) |
| 9　PINN 的约束与优化器 | 5.2 节 | [exp09-pinn-train](exp09-pinn-train/README.md) |
| 10　四种初值与非负性 | 5.3 节 | [exp10-pinn-positive](exp10-pinn-positive/README.md) |
| 11　条件网络与未见峰位置 | 5.4 节 | [exp11-pinn-centers](exp11-pinn-centers/README.md) |
| 12　一维七点查询 | 6.1 节 | [08-terminal-benchmark](08-terminal-benchmark/README.md) |
| 13　一至六维的时间和内存 | 6.2 节 | [09-dimension-budget](09-dimension-budget/README.md) |
| 14　差分网格加密和误差分解 | 附录 A | [exp14-fd-refinement](exp14-fd-refinement/README.md) |

[Markdown 草稿](../report-draft.md)的实验 8、9 分别对应论文的实验 12、13。草稿中的[十二维内存下界实验](10-coupled-memory/README.md)另存于 `10-coupled-memory/`，与论文实验 10 的四种初值对照分开保存。

## 随机误差的波动

实验 1–3 从种子 20261116 分配独立随机流。实验 1 用十批均值检验离散期望。实验 2、3 每种配置重复 30 批。例如固定 $N=n=8$，把每批路径数从 256 增至 16,384 后，[30 个估计值](02-walk-samples/archive/batches.csv)的样本标准差从 0.01167 降至 0.00122。这个量反映抽样波动，对解析解的 RMSE 还受网格偏差影响。

实验 8–13 的 PINN 固定配点种子 2026，分别用 7、17、27 初始化网络。实验 12 的随机游走也用这三个种子。下表从各项归档中选取代表性配置，列出三次独立运行的终态 RMSE。百分数表示相对 RMSE，其余为绝对 RMSE。实验 12、13 只有三次都达标的配置才能入选。

| 实验与原始记录 | 配置 | 中位数 | 最小值至最大值 |
|---|---|---:|---:|
| [8 六维显存](high-dimension/results/formal/summary.csv) | A100，精修 PINN | 1.869% | 1.732%–1.950% |
| [9 硬约束](exp09-pinn-train/results/metrics.csv) | Adam 后接 L-BFGS | 1.58 × 10⁻⁵ | (1.34–4.27) × 10⁻⁵ |
| [10 中央窄峰](exp10-pinn-positive/pinn_feasibility/nonnegative/grouped_snapshots.csv) | 非负 PINN | 6.97 × 10⁻⁴ | (5.54–15.5) × 10⁻⁴ |
| [11 条件网络](exp11-pinn-centers/results/heldout_by_seed.csv) | 预设峰形加网络修正，$c=0.425$ | 0.773% | 0.554%–1.098% |
| [12 七点游走](08-terminal-benchmark/archive/classical-predictions.csv) | 配置 120，每点 1,024 条路径 | 5.49 × 10⁻³ | (4.52–5.84) × 10⁻³ |
| [12 七点 PINN](08-terminal-benchmark/pinn_results.csv) | Adam 后接 L-BFGS | 2.29 × 10⁻⁵ | (1.29–4.22) × 10⁻⁵ |
| [13 六维内存](09-dimension-budget/comparison/summary.csv) | M5，精修 PINN | 1.890% | 1.660%–1.918% |

实验 11 在此固定一个峰位置以观察初始化的影响。论文按训练范围内、外分别汇总，合并各组全部位置和种子后取中位数。核对论文数字时请使用归档预测。重新训练时，硬件和库版本的差异可能改变 L-BFGS 的线搜索过程。

## 耗时和内存的统计口径

编译、绘图和用参考解评分均在计时区间外。下面的耗时范围为实测最小值至最大值。

- **实验 4–7、14。** 预热后逐轮将批耗时除以调用次数，再取九轮中位数。游走计入 R 包装、C++ 模拟和结果归约，卷积分别测量纯求解与含输入准备的完整调用。[实验 14](exp14-fd-refinement/results/environment.txt) 只计 C++ 内的内存分配、隐式分解和时间推进，不含 R 接口与初值采样。
- **实验 9。** 累计训练时间只包括优化过程，初始化、预热和预测另计。硬约束下，Adam 接 L-BFGS 的三次累计训练耗时为 6.10–6.39 秒，中位数为 6.29 秒。
- **实验 12。** [差分、卷积和游走](08-terminal-benchmark/run_classical.R)先计算预测并记录进程峰值 RSS，再校准批量，取七轮平均单次耗时的中位数。[PINN](08-terminal-benchmark/pinn_benchmark.py)从初始化计至首次返回七点预测，包含[一次不更新权重的导数预热](baselines/pinn/pinn.py)。精修方案的首批耗时为 4.43–4.49 秒，中位数为 4.44 秒。
- **实验 8、13。** 网格法预热后重复五轮，计入初值准备、求解与插值。[PINN](high-dimension/pinn_solver.py)计入初始化、累计训练和该阶段首次查询，扣除预热。网格法取五轮中位数，PINN 取三种子中位数。实验 8 在计时前后同步 CUDA，记录张量峰值显存。[实验 13](09-dimension-budget/run_comparison.py)记录整个 CPU 进程的峰值驻留内存（RSS），含解释器与数值库。一维入选的 Adam 耗时 3.60 秒，263 MiB 的峰值则涵盖随后的 L-BFGS 精修。

## 如何运行

原项目的 [E0 检验](original/scripts/01_tests.R) 和 [E1–E6 实验脚本](original/scripts/02_run.R) 使用相对路径，可在 `code/original/` 中运行。

以下以实验 6 为例。运行实验 1–7 中的其他实验时，替换为表中相应的目录名即可。如果当前就在 `code/` 目录内，省去命令里的 `code/` 前缀。

```sh
Rscript --vanilla code/06-gaussian-kernel/run.R archive
Rscript --vanilla code/06-gaussian-kernel/run.R archive tmp/06-archive
Rscript --vanilla code/06-gaussian-kernel/run.R rerun tmp/06-rerun
```

- 第一条只需基础 R，从原始记录核对报告数值，在终端打印汇总。
- 第二条把归档汇总写到指定的新目录。实验 02 至 07 同时输出图形 PDF。实验 01 输出两项检验的 CSV。
- 第三条在本机重新求解。精度实验复用原种子，耗时实验重新预热、校准批量、执行九轮测量。省略末尾路径会在实验目录内创建带时间戳的新目录。
- 单项 README 列出本项的参数、输出文件、原始记录和判定方式。七项实验复用原项目的 R 接口和 C++ 内核。两个计时脚本增加了单项扫描入口，并记录本机信息。游走计时时，R 与 C++ 在小样本检验中的总路径数、未触边路径数和实际总步数须完全一致。单条路径触边记零，始终未触边则取回溯终点处的初值。比较这些样本值的和与平方和时，绝对容差为 $10^{-12}$，以容纳浮点乘加的舍入差异。相同 C++ 算法在不同线程数下仍逐块核对。实验 02 至 07 的 `figure.png` 为幻灯片原图。[R 接口](shared/R) · [C++ 内核](shared/src) · [配套计时脚本](shared/scripts)

## 从头重跑的环境

实验 1–7 的正式记录使用 Windows 11、R 4.6.1、Rcpp 1.1.2、RcppArmadillo 15.6.0-1 和 Rtools 的 GCC。核验这七项归档只需基础 R。完整重测需要可供 R 使用的 C++17 编译器和 OpenMP。实验 05、07 会在并行区检查实际获得的 1、2、4、8 个线程。已配置编译器后，可在 R 中安装两个依赖包。实验 8–14 的平台、依赖版本与安装命令见[提交材料说明](../README.md)和[安装与重跑命令](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/blob/ffc715cfa03e0cfe4cb23c23efc749138973d435/README.md#从头运行)。

```r
install.packages(c("Rcpp", "RcppArmadillo"), repos = "https://cloud.r-project.org")
```

在 macOS 上，编译时需要让 Rcpp 的编译器找到 `omp.h`，并能链接 `libomp`。CRAN 版 R 自带的 `libomp.dylib` 位于 `R.home("lib")`，OpenMP 头文件需另行提供。本次也在 Apple 芯片的 macOS、R 4.6.2 上实际重跑了七项实验。实验 01 的十批检验重现 $z=0.0502879$，实验 02、03 重现了归档误差表，实验 04 至 07 核对了实际线程数并重新计时。实验 04 至 07 在正文中采用原始 i7-11800H 测量值。[R 项目的 macOS OpenMP 工具说明](https://mac.r-project.org/openmp/)

<details>
<summary>在本项目使用的 Apple 芯片 Mac 上配置临时编译环境</summary>

以下命令适用于配有 Xcode Command Line Tools 和 CRAN 版 R 4.6.2 的 arm64 macOS。它将 R 包和 OpenMP 头文件放进独立临时目录，链接这版 R 自带的运行库。在同一终端中执行后即可运行上面的 `rerun` 命令。

```sh
drift_build_dir=$(mktemp -d)
mkdir -p "$drift_build_dir/rlib"
export R_LIBS_USER="$drift_build_dir/rlib"
Rscript --vanilla -e 'install.packages(c("Rcpp", "RcppArmadillo"), repos="https://cloud.r-project.org", type="binary")'

curl -fL https://mac.r-project.org/openmp/openmp-19.1.5-darwin20-Release.tar.gz -o "$drift_build_dir/openmp.tar.gz"
tar -xzf "$drift_build_dir/openmp.tar.gz" -C "$drift_build_dir" usr/local/include/omp.h
export DRIFT_OMP_INCLUDE="$drift_build_dir/usr/local/include"
export R_MAKEVARS_USER="$drift_build_dir/Makevars"
cat > "$R_MAKEVARS_USER" <<'MAKEVARS'
CPPFLAGS += -I"$(DRIFT_OMP_INCLUDE)"
LDFLAGS += -L$(R_HOME)/lib
FLIBS = $(R_HOME)/lib/libgfortran.5.dylib $(R_HOME)/lib/libquadmath.0.dylib
MAKEVARS
```

</details>

各实验的 `archive/` 只收录本项核验所需的记录。早期精度记录和补充计时分批保存，核宽实验尤其需要同时读取两批数据。在实验 06 中，误差来自 E3 的内部节点预测，耗时来自较晚的九轮计时。原配置、随机流和机器信息随各批记录保存在仓库中。[精度批次](../data/original/openmp-final-20261117) · [游走计时](../data/original/walk-cost-20261118) · [卷积计时](../data/original/gaussian-cost-20261118)
