# 漂移扩散方程的数值实验

每个实验目录包含运行入口、README 和本实验使用的归档数据。共享求解器随目录提供，单独复制整个 `code/` 即可核验或重新计算。表中的页码对应项目演示稿，报告第 3 节讨论反向随机游走，第 4 节讨论高斯核直接卷积。[最终报告草稿](../report-draft.md) · [项目幻灯片](../presentation/slides.pdf)

| 实验 | 幻灯片 | 主要输出 |
|---|---:|---|
| [01　小网格正确性检验](01-walk-check/README.md) | 12 | R 与 C++ 的路径统计量一致性、十批均值的标准化偏差 |
| [02　路径数与抽样误差](02-walk-samples/README.md) | 13 | 两个网格、四种路径预算下相对离散解和解析解的 RMSE |
| [03　网格加密与总误差](03-walk-grid/README.md) | 14 | 固定 4096 条路径时三个网格的离散偏差和总 RMSE |
| [04　时间和空间网格的开销](04-walk-grid-cost/README.md) | 15 | 两个独立扫描的完整单点求解耗时 |
| [05　随机游走串并行比较](05-walk-parallel/README.md) | 16 | 相同路径下，独立串行编译与 OpenMP 1、2、4、8 线程的耗时、加速比 |
| [06　卷积核宽度](06-gaussian-kernel/README.md) | 23 | 六个核宽的内部节点 RMSE、求解耗时及准备加求解的耗时 |
| [07　卷积整曲线并行加速](07-gaussian-parallel/README.md) | 24 | 513 点和 8193 点两种规模的纯求解与完整调用加速比 |

第 6 节增加了三项固定误差上限的对照。实验 8 在同一台 CPU 上比较六种方法。实验 9 在同一张 GPU 上比较显式 Euler 与 PINN。实验 10 利用初值的乘积结构求六维卷积，沿用实验 9 的查询点。各项的运行入口、原始数据和计时范围见对应目录。[08　一维七点查询](08-terminal-benchmark/README.md) · [09　升维的时间与显存](09-dimension-budget/README.md) · [10　可分离初值的六维卷积](10-separable-convolution/README.md)

## 如何运行

原项目的 [E0 检验](original/scripts/01_tests.R) 和 [E1–E6 实验脚本](original/scripts/02_run.R) 使用相对路径，可在 `code/original/` 中运行。

实验 01 至 07 可从报告目录（包含 `code/` 和 `report-draft.md`）执行以下命令，将目录名换成表中任意一项即可。如果当前就在 `code/` 目录内，省去命令里的 `code/` 前缀。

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

正式记录使用 Windows 11、R 4.6.1、Rcpp 1.1.2、RcppArmadillo 15.6.0-1 和 Rtools 的 GCC。R 本身即可运行归档核验。完整重测需要可供 R 使用的 C++17 编译器和 OpenMP。实验 05、07 会在并行区检查实际获得的 1、2、4、8 个线程。已配置编译器后，可在 R 中安装两个依赖包。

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
