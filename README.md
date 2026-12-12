# 漂移扩散方程的数值求解与计算成本比较

[论文 PDF · 8 页](report/report.pdf) · [LaTeX 源码](report/report.tex) · [团队展示](report/slides.pdf) · [14 项实验](report/code/README.md) · [GitHub 仓库](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation)

同一个漂移扩散问题，给定查询位置和误差上限，怎样用更少的时间和内存得到数值解？我们从反向随机游走理解扩散与高斯核的关系，利用零边界和奇延拓直接卷积求终态解，再用物理信息神经网络（PINN）考察多维网格的内存开销。显式 Euler、隐式 Euler 和 Crank–Nicolson（CN）提供经典差分基准。

## 正式提交与历史版本

**论文与实验代码的最终 commit ID**　[`ffc715cfa03e0cfe4cb23c23efc749138973d435`](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/commit/ffc715cfa03e0cfe4cb23c23efc749138973d435)

登记版本号的后续提交只更新 README。两份报告的 SHA-256 均为 `d1b17bf4e0f9eea84204fadaac950e03075440dec6ebe83e91f48ba367541703`。

[`report/`](report/) 是正式提交目录，可单独导出。复现按论文表 1 的顺序编号，[附录 B](report/report.pdf#page=8)列出了核验与重跑命令。

| 材料 | 用途 |
|---|---|
| [`report/report.pdf`](report/report.pdf) · [`report/report.tex`](report/report.tex) | 八页双栏论文。根目录的 [`report.pdf`](report.pdf) 是同一份文件。 |
| [`report/slides.pdf`](report/slides.pdf) | 36 页团队展示，与根目录 [`slides.pdf`](slides.pdf) 一致。实验 1–7 的页码链接指向[游走与卷积分稿](report/presentation/slides.pdf)。 |
| [`report/code/`](report/code/) | 14 项实验、共享求解器、测试、逐次记录和 31 个模型。请保持目录结构，详见[误差波动](report/code/README.md#随机误差的波动)和[计时与内存口径](report/code/README.md#耗时和内存的统计口径)。 |
| [`report/materials.md`](report/materials.md) | 资料、图表与草稿索引。`report-draft.md` 中的十二维补充实验沿用草稿编号。 |

[戴桂升的开发记录](guisheng-dai/)和[顾正煊的开发记录](zhengxuan_gu/)保留在历史目录，正式实验可独立运行。排版前的 [20 页详稿](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/blob/e3ef44bca627dc98155ec93a1f6a2d20e2fa2d55/report/report.pdf)及[对应源文件](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/blob/e3ef44bca627dc98155ec93a1f6a2d20e2fa2d55/report/report.tex)已保存在 Git 历史。早期英文版脚本、图表和数据归入[历史稿](guisheng-dai/archive/english-report/)。

## 成员与分工

| 成员 | 主要工作 |
|---|---|
| 戴桂升（Guisheng Dai） | 反向随机游走与高斯卷积的推导、边界处理、R 参考实现、Rcpp 和 OpenMP 优化、误差与并行性能实验，整理多维显存及跨方法对照。 |
| 顾正煊（Zhengxuan Gu） | 三种差分格式的实现、网格加密与误差分解，一维 PINN 的约束和优化器比较、不同初值与非负性检验、未见峰位置的预测。 |

## 主要结果

- **一维七点查询。** 在 Apple M5 单线程上，绝对 RMSE 上限为 $10^{-6}$ 时，卷积用时 6.81 微秒，最快达标的差分格式 CN 用时 56.34 微秒。这一优势依赖于初值经变换后只有一个正弦模态。误差上限放宽到 $10^{-2}$ 时，三种差分在粗网格上均只需约 6 微秒。[逐轮计时](report/code/08-terminal-benchmark/archive/classical-timings.csv)
- **六维 4,096 点查询。** 同一 CPU 上，相对 RMSE 上限为 2% 时，卷积、显式 Euler 和 PINN 分别耗时 0.417、4.98 和 21.02 秒，进程峰值内存分别为 1,535、1,534 和 293 MiB。PINN 节省内存，但首次求解要计入训练。上限收紧到 1% 时，三个方法在已测配置中都未达标。[按误差筛选的结果](report/code/09-dimension-budget/results/selected.csv)

<a id="report-reproduction"></a>

## 快速运行

以下为 macOS 或 Linux 终端命令。从仓库根目录执行一次 `cd report`，后续命令均以 `report/` 为工作目录。核对第一个实验只需基础 R。

```sh
cd report
Rscript --vanilla code/01-walk-check/run.R archive
```

两项检查均应为 `TRUE`，标准化偏差 $|z|=0.0502879$，低于阈值 4。这条命令读取原记录。按下文配置好 Rcpp 和 OpenMP 后，运行 `Rscript --vanilla code/01-walk-check/run.R rerun tmp/check` 即可用种子 20261116 重新模拟 10 批，每批 4,096 条路径。

### 小例子 · 在五个节点上推进一步

安装 Rcpp 和 C++ 编译器后，以下代码调用[实验 14 的求解器](report/code/exp14-fd-refinement/R/solver.R)。在第二个节点放一个单位脉冲，用显式 Euler 推进 0.1 个时间单位。两个端点固定为零，结果应为 `0.00 0.84 0.04 0.00 0.00`。最后一行检验结果与手算值的最大绝对差。

```sh
Rscript --vanilla - <<'RS'
root <- "code/exp14-fd-refinement"
source(file.path(root, "R", "solver.R"))
load_fd_solver(root)
u <- solve_fd("explicit_euler", c(0, 1, 0, 0, 0), T = 0.1, n = 1)
print(u)
stopifnot(max(abs(u - c(0, 0.84, 0.04, 0, 0))) < 1e-12)
RS
```

## 实验索引

| 论文位置 | 实验与运行说明 | 核对内容 |
|---|---|---|
| 第 3.3 节 | [1 小网格检验](report/code/01-walk-check/README.md) · [2 路径数](report/code/02-walk-samples/README.md) · [3 网格加密](report/code/03-walk-grid/README.md) | 同一随机流的 R 与 C++ 结果、离散期望、抽样误差和离散偏差 |
| 第 3.4 节 | [4 单点开销](report/code/04-walk-grid-cost/README.md) · [5 游走并行](report/code/05-walk-parallel/README.md) | 时间步数、空间分段数和线程数对耗时的影响 |
| 第 4.4–4.5 节 | [6 卷积核宽度](report/code/06-gaussian-kernel/README.md) · [7 整曲线并行](report/code/07-gaussian-parallel/README.md) | 截断误差、求解时间、两种规模的加速比 |
| 第 5.1 节 | [8 六维显存](report/code/high-dimension/README.md) | A100 上的显式 Euler 和 PINN |
| 第 5.2–5.4 节 | [9 训练策略](report/code/exp09-pinn-train/README.md) · [10 非负性](report/code/exp10-pinn-positive/README.md) · [11 条件网络](report/code/exp11-pinn-centers/README.md) | 初边值约束、优化器、四种初值和未见峰位置 |
| 第 6.1 节 | [12 一维七点对照](report/code/08-terminal-benchmark/README.md) | 六种方法按绝对 RMSE 上限筛选，目录沿用 `08-terminal-benchmark` |
| 第 6.2 节 | [13 多维内存对照](report/code/09-dimension-budget/README.md) | 一至六维按相对 RMSE 上限筛选，使用 `09-dimension-budget/comparison/` 中的 CPU 记录 |
| 附录 A | [14 差分网格加密](report/code/exp14-fd-refinement/README.md) | 三种格式的时间误差、空间误差及抵消现象 |

## 核对归档

核对全部 14 项只需基础 R、Python 3.12 和 NumPy，无需编译、训练或租用 GPU。实验 1 读取两项检验记录，其余脚本按各自的归档内容重算误差、核对计时或重新筛选达标配置。下列命令仍从 `report/` 执行。

```sh
python3.12 -m venv tmp/verify
. tmp/verify/bin/activate
python3 -m pip install numpy==2.3.5

(
  set -e
  for script in code/0[1-7]-*/run.R; do
    Rscript --vanilla "$script" archive || exit 1
  done
  python3 code/high-dimension/verify_results.py code/high-dimension/results/formal
  python3 code/exp09-pinn-train/run.py archive
  python3 code/exp10-pinn-positive/run.py archive
  python3 code/exp11-pinn-centers/run.py archive
  Rscript --vanilla code/08-terminal-benchmark/run_classical.R archive
  python3 code/08-terminal-benchmark/pinn_benchmark.py archive
  Rscript --vanilla code/09-dimension-budget/run.R
  Rscript --vanilla code/exp14-fd-refinement/run.R archive
)
deactivate
```

[十二维补充实验](report/code/10-coupled-memory/README.md)与 [A800 补充测量](report/code/09-dimension-budget/a800/formal/)沿用草稿的设置和编号。需要查阅这些记录时，可在 CPU 上另行执行下列命令。

```sh
Rscript --vanilla code/09-dimension-budget/run.R code/09-dimension-budget/a800/formal
Rscript --vanilla code/10-coupled-memory/run.R code/10-coupled-memory/laptop
Rscript --vanilla code/10-coupled-memory/run.R
```

## 从头运行

环境就绪后，按原平台依次完成论文 14 项实验，**预计约需 30–45 分钟**，不含安装、排队和补充实验。这个估算依据各批次记录，未对整套流程连续计时。其中[实验 8](report/code/high-dimension/results/formal/completion.json)约 819 秒，[实验 9](report/code/exp09-pinn-train/results/experiment.json)约 65 秒，[实验 13](report/code/09-dimension-budget/comparison/completion.json)约 203 秒。重新计时会受处理器、线程配置和系统负载影响。

| 实验 | 原测量平台和主要版本 |
|---|---|
| 1–7 | Windows 11，Intel Core i7-11800H，R 4.6.1，Rcpp 1.1.2，RcppArmadillo 15.6.0-1，C++17 和 OpenMP。并行比较使用 1、2、4、8 线程。 |
| 8 | [Linux，NVIDIA A100 40 GB](report/code/high-dimension/results/formal/environment.json)，Python 3.12.3，NumPy 2.3.2，PyTorch 2.8.0+cu128，CUDA 12.8。 |
| 9–11、14 | Apple M3，16 GB，单线程。Python 3.12.7，NumPy 1.26.4，SciPy 1.13.1，pandas 2.2.2，PyTorch 2.10.0。[差分实验](report/code/exp14-fd-refinement/results/environment.txt)使用 R 4.4.2、Rcpp 1.1.1 和 C++11。 |
| 12、13 | Apple M5，24 GB，CPU 单线程。[R 4.6.2、Rcpp 1.1.2、RcppArmadillo 15.8.0.1](report/code/08-terminal-benchmark/archive/classical-environment.txt) 和 [Python 3.12.16、NumPy 2.3.5、PyTorch 2.8.0](report/code/09-dimension-budget/comparison/environment.json)。峰值 RSS 采集支持 macOS 和 Linux。 |

以下命令按环境分组，Python 用独立虚拟环境隔离不同版本。每次重跑请使用新的结果目录。`tmp/` 中的文件可留在本地，原始记录保留在 `code/` 各实验目录。

### R 和 C++ · 实验 1–7、14 及实验 12 的传统方法

Rcpp 在首次运行时编译。先配置支持 C++17 和 OpenMP 的编译器，例如 GCC 或带 libomp 的 Clang。macOS 可参照[编译器与 OpenMP 配置](report/code/README.md#从头重跑的环境)。实验 10 的差分对照也使用 Rcpp。

```sh
Rscript --vanilla -e 'install.packages(c("Rcpp", "RcppArmadillo"), repos="https://cloud.r-project.org")'
Rscript --vanilla code/exp14-fd-refinement/tests/test_solver.R
(
  for script in code/0[1-7]-*/run.R; do
    name=$(basename "$(dirname "$script")")
    Rscript --vanilla "$script" rerun "tmp/$name" || exit 1
  done
)
Rscript --vanilla code/exp14-fd-refinement/run.R rerun tmp/fd14
Rscript --vanilla code/08-terminal-benchmark/run_classical.R rerun tmp/one-d
```

### 一维网络 · 实验 9–11

```sh
python3.12 -m venv tmp/pinn
. tmp/pinn/bin/activate
python3 -m pip install numpy==1.26.4 scipy==1.13.1 pandas==2.2.2 torch==2.10.0
python3 -m pip install pytest==9.2.0 matplotlib==3.11.2
python3 -m pytest -q code/exp09-pinn-train/tests code/exp10-pinn-positive/initial_function_comparison/tests
python3 code/exp09-pinn-train/run.py rerun tmp/pinn9
python3 code/exp10-pinn-positive/run.py rerun tmp/pinn10
python3 code/exp11-pinn-centers/run.py rerun tmp/pinn11
deactivate
```

pytest 和 Matplotlib 分别用于测试和重绘。实验 9–11 随附 31 个模型文件。复查原预测时可直接读取归档，重新训练时即使用相同种子，L-BFGS 的线搜索轨迹也可能随硬件和库版本变化。

### CPU 对照 · 实验 12 的 PINN 及实验 13

```sh
python3.12 -m venv tmp/cpu
. tmp/cpu/bin/activate
python3 -m pip install numpy==2.3.5 torch==2.8.0
python3 code/high-dimension/run.py check tmp/small --device cpu
python3 code/08-terminal-benchmark/pinn_benchmark.py rerun tmp/one-d-pinn
python3 code/09-dimension-budget/run_comparison.py full tmp/multi-d --device cpu
Rscript --vanilla code/09-dimension-budget/run.R tmp/multi-d tmp/multi-d-tables
deactivate
```

### 单卡显存测量 · 实验 8

在支持双精度和 CUDA 的 Linux 主机上执行。先用小规模检查验证方程残差、初边值和训练流程，再运行正式配置。

```sh
python3.12 -m venv tmp/gpu
. tmp/gpu/bin/activate
python3 -m pip install numpy==2.3.2
python3 -m pip install torch==2.8.0 --index-url https://download.pytorch.org/whl/cu128
python3 code/high-dimension/run.py check tmp/gpu-check --device cuda
python3 code/high-dimension/run.py full tmp/a100 --device cuda
python3 code/high-dimension/verify_results.py tmp/a100
deactivate
```

## 如何解读测量结果

- 实验 2、3 每种配置做 30 批独立模拟，分别与离散期望和解析解比较。实验 4–7 预热后计时 9 轮，卷积实验区分求解内核与含准备工作的完整调用。实验 14 的差分计时覆盖求解器内部的分配、分解和推进。
- 实验 8 和 13 的网格法取预热后 5 轮的中位数，GPU 计时前后同步 CUDA。实验 8 报告 GPU 张量峰值显存，实验 13 报告整个 CPU 进程的峰值驻留内存（RSS），两者不能直接相减。实验 13 的一维 PINN 选中 Adam 阶段，3.60 秒计至该阶段首次预测，263 MiB 则包含随后精修阶段的内存。
- 实验 12 的传统方法先求解并校准，再测 7 轮。PINN 从初始化计至首次查询，包括一次不更新权重的导数预热。这里比较首次获得答案的开销，不能将 PINN 一列解读为纯推理时间。[计时入口](report/code/08-terminal-benchmark/pinn_benchmark.py) · [训练初始化](report/code/baselines/pinn/pinn.py)
- 实验 12、13 中的随机方法要求三个种子全部达标。以六维 PINN 精修后的相对 RMSE 为例，按种子 7、17、27 排列，[实验 13 的 M5 结果](report/code/09-dimension-budget/comparison/summary.csv)依次为 1.660%、1.890%、1.918%，[实验 8 的 A100 结果](report/code/high-dimension/results/formal/summary.csv)依次为 1.732%、1.950%、1.869%。同一机器内比较耗时，跨平台只核对误差与趋势。

## 重绘与编译

运行 `Rscript --vanilla make_theory_figures.R` 可重绘图 1、5，[脚本](report/make_theory_figures.R)会更新 `figures/` 中的同名文件。图 2 为[随稿的静态示意图](report/figures/backward-walk-paths.png)。图 3、4 和 6 可用归档重绘。运行以下命令前请先按上文创建 `tmp/pinn` 环境并安装绘图依赖。结果输出到 `tmp/`。论文表格的数值可由上面的归档核验命令复算。

```sh
Rscript --vanilla code/02-walk-samples/run.R archive tmp/samples
Rscript --vanilla code/04-walk-grid-cost/run.R archive tmp/grid-cost
tmp/pinn/bin/python3 code/exp10-pinn-positive/initial_function_comparison/scripts/plot_report_profiles.py --output tmp/pinn-profiles.png
```

安装带 XeLaTeX、ctex、Fandol、fancyvrb 和 latexmk 的 TeX Live。图 6 直接取自[实验 10 的归档](report/code/exp10-pinn-positive/initial_function_comparison/results/figures/report_profiles.png)。**从仓库根目录**运行[编译脚本](build-report.sh)，它把中间文件留在 `tmp/latex/`，检查页数、排版溢出和交叉引用，通过后同步两份报告并比对团队展示文件。

```sh
sh build-report.sh
```

如果手头只有 `report/`，在该目录执行下列命令，生成 `tmp/pdf/report.pdf`。

```sh
mkdir -p tmp/pdf
latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=tmp/pdf report.tex
```

## 实现、来源与 AI 使用声明

**数据和实现。** 算例、初值、网格、训练配点和查询点均由程序生成，无需下载市场数据。两位成员实现了[游走和卷积内核](report/code/shared/src/)、[三种差分格式](report/code/exp14-fd-refinement/)、[一维 PINN](report/code/exp09-pinn-train/src/) 和[多维求解与评测](report/code/high-dimension/)。Rcpp 连接 R 与 C++，OpenMP 并行处理独立路径块或输出节点，PyTorch 提供张量运算、自动微分和优化器。实验 12 复用本组[差分和 PINN 实现](report/code/baselines/)，实验 13 与实验 8 共用测试问题和求解器，另实现[逐轴卷积](report/code/09-dimension-budget/convolution_solver.py)。

**外部资料。** 定价模型、差分、中心极限定理、热方程与 PINN 的来源见[论文参考文献](report/report.pdf#page=7)。并行循环和线程安全写法参考课程材料 `openmp-basics.md`、`image-convolution-openmp.cpp`。随机流递推参考 R 源码 `src/main/RNG.c`，由 `parallel::nextRNGStream` 分流并和 R 逐块核对。早期演示使用 Jose Paulo Marchezi 的 CleanEasy Beamer 主题，保留[原始许可](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/blob/main/guisheng-dai/report/template/LICENSE)。

**全项目 AI 声明。** 两位成员在方案讨论、部分代码和绘图脚本编写、调试、结果分析及文稿整理中使用了 ChatGPT、Codex 和 Gemini。验证包括手算差分单步、稠密矩阵与半离散矩阵指数对照、R 和 C++ 同流检查、串并行一致性、自动微分和边界测试、[正弦展开与镜像热核交叉核对](report/code/exp10-pinn-positive/initial_function_comparison/results/reference/checks.csv)、模型重载及逐点重算误差。

## 导出提交材料

报告与实验在同一 Git 版本中维护。在仓库根目录执行以下命令，可将正式目录导出为 ZIP。先将 `name` 中的两个学号替换为组员学号。导出使用已提交的文件，不会打入本地缓存、未跟踪文件或两个历史目录。

```sh
name=final-学号1-学号2
git archive --format=zip --prefix="$name/" -o "$name.zip" HEAD:report
```
