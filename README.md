# Numeric Methods for the Drift-Diffusion Equation

本项目比较 [idea.md](idea.md) 中的四种漂移扩散方程求解方法。项目仓库：[LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation)。

- **核心提交文档**：[期末报告 `report.pdf`（8 页学术定稿）](report.pdf) · [课堂展示幻灯片 `slides.pdf`](slides.pdf) · [报告 XeLaTeX 源码 `report_tex/report.tex`](report_tex/report.tex)
- **最终提交 Commit ID**：代码与实验主体基于 `3f701218e1c28bfa0ef980d82a11bbb29d8be2f1`（*推送最终提交后更新为最新完整 commit ID*）

<a id="report-reproduction"></a>

## 报告实验与复现

下表按提交版 `report.pdf` 的章节排列。一维实验共用漂移系数 0.2、扩散系数 0.05、终止时间 0.5 和两端零边界。各节在此基础上分别改变网格、路径数、卷积核宽、训练方案或初值。第 5 节比较同一批查询点达到给定误差上限时的耗时与内存。

| 对应内容 | 可以核对什么 | 实现、配置与结果 |
| --- | --- | --- |
| 第 1 节 · 问题背景与共同实验基准 | 多资产期权 PDE、初边值、一维解析解与方法工具栈（表 1） | [一维实验设置](guisheng-dai/numeric-experiment-plan.md) · [精度分析](report/theory/01-accuracy.md) |
| 第 2 节 · 经典有限差分与反向随机游走 | 联合加密网格（表 2）、固定空间网格时的时间误差抵消、随机路径离散期望核验（图 2）与 OpenMP 加速（表 3） | [差分网格与时间步](zhengxuan_gu/method_3_finite_difference/README.md) · [小网格正确性](report/code/01-walk-check/README.md) · [路径数与抽样误差](report/code/02-walk-samples/README.md) · [游走并行](report/code/05-walk-parallel/README.md) |
| 第 3 节 · 零边界高斯核直接卷积与并行加速 | 消漂移与周期奇延拓、改变核宽后的误差与耗时（表 4）、整曲线串行与 OpenMP 计时（表 5） | [核宽实验](report/code/06-gaussian-kernel/README.md) · [整曲线并行](report/code/07-gaussian-parallel/README.md) |
| 第 4 节 · PINN 的约束、优化与初值敏感性 | 软约束与硬约束、Adam 与有限内存拟牛顿法（L-BFGS，表 6）、四种初值与保非负输出（图 4、表 7）及冻结权重后的未见峰位置泛化 | [训练与逐种子指标](zhengxuan_gu/method_4_pinn/README.md) · [四种初值的终态结果](zhengxuan_gu/initial_function_comparison/results/terminal_comparison.csv) · [图 4 绘图脚本](zhengxuan_gu/initial_function_comparison/scripts/plot_report_profiles.py) · [截零、非负训练和条件网络的复现说明](zhengxuan_gu/pinn_feasibility/README.md) · [未见峰位置的误差汇总](zhengxuan_gu/pinn_feasibility/conditional/results/heldout_summary.csv) |
| 第 5 节 · 统一误差门槛下的跨方法与高维成本对比 | 一维七点六方法对比（表 8）、一至六维散点 GPU 对照与插值诊断（表 9）、可分离初值下的六维降维卷积（表 10） | [实验 8 · CPU](report/code/08-terminal-benchmark/README.md) · [实验 9 · GPU 配置与达标表](report/code/09-dimension-budget/README.md) · [实验 10 · 可分离卷积](report/code/10-separable-convolution/README.md) |
| 第 6 节 · 结论、方法局限与复现资源说明 | 算法选择顺序、适用边界、四套测试平台环境与完整重跑耗时预算 | [高维实验环境与校验](report/code/high-dimension/REPORT.md) · [计算与存储开销推导](report/theory/02-computational-cost.md) |

**依赖与版本。** R 端实验使用 R `4.4.2` / `4.6.1`、`Rcpp` `1.1.1+`、`RcppArmadillo` `15.6.0-1` 及支持 C++17 / `OpenMP` 的编译器（GCC `14.3` 或 Clang + `libomp`）；Python 端实验使用 Python `3.12`、`NumPy` `1.26`、`SciPy` `1.13`、`pandas` `2.2`、`PyTorch` `2.8` / `2.10`（实验 9 GPU 重测需 CUDA `12.8` 双精度支持）、`Matplotlib` `3.9` 与 `pytest`。安装命令：`Rscript --vanilla -e 'install.packages(c("Rcpp", "RcppArmadillo"), repos="https://cloud.r-project.org")'` 及 `python3 -m pip install numpy scipy pandas torch matplotlib pytest`。完整从头重跑全部实验预计耗时 **30–45 分钟**。

**快速复核。** 在完整仓库的根目录打开终端。以下命令只需 R，从保存的逐批结果重算实验 3 的两种 RMSE，并从高维归档重新筛选实验 9 的达标配置。第二条复核使用 GPU 上保存的结果，在普通 CPU 上即可运行。

```sh
cd report
Rscript --vanilla code/03-walk-grid/run.R archive
Rscript --vanilla code/09-dimension-budget/run.R
```

<details>
<summary>实验 1–7：重算归档、重新模拟和绘图</summary>

从仓库根目录进入 `report/`。下面的 shell 循环按顺序核对全部七项实验。实验 1 的历史归档保留两项检验结果，重新模拟可生成十批估计；其余归档包含逐批预测或计时记录。

```sh
cd report
for script in code/0[1-7]-*/run.R; do
  Rscript --vanilla "$script" archive || break
done
```

导出表和图时，在 `archive` 后给出输出目录。用 `rerun` 可从头求解并在本机重新计时。重测需要 Rcpp、RcppArmadillo 和支持 OpenMP 的 C++17 编译器。原报告的实验 4–7 在 i7-11800H 上计时。下例在 `report/` 运行，最后一条重绘正文使用的理论示意图。[各实验入口与编译说明](report/code/README.md) · [示意图脚本](report/make_theory_figures.R)

```sh
Rscript --vanilla code/05-walk-parallel/run.R archive tmp/walk-parallel-archive
Rscript --vanilla code/02-walk-samples/run.R rerun tmp/walk-samples-rerun
Rscript --vanilla code/07-gaussian-parallel/run.R rerun tmp/convolution-parallel-rerun
Rscript --vanilla make_theory_figures.R
```

</details>

<details>
<summary>一维差分、PINN 与未见峰位置：运行测试、重训及评分</summary>

从仓库根目录开始。以下命令运行差分求解器和网络的测试，再做一次短训练。原一维实验在 Apple M3 上用单线程 CPU 和双精度运行。完整依赖、版本及网格加密、三种子训练与跨初值实验的命令见[一维实验运行顺序](zhengxuan_gu/README.md)。

```sh
cd zhengxuan_gu
Rscript --vanilla method_3_finite_difference/tests/test_solver.R
python3 -m pytest -q method_4_pinn/tests initial_function_comparison/tests
python3 method_4_pinn/scripts/run_experiments.py --seeds 7 --adam-steps 5 --lbfgs-iterations 3 --output /tmp/drift-pinn-smoke
```

继续从 `zhengxuan_gu/` 进入补充实验目录。第一条 Python 命令复查已有预测截零后的误差。后两条在五个峰位置上训练条件网络，随后冻结权重，在四个训练范围内的新位置和两个范围外位置评分。非负输出网络对四种初值分别重训的命令见[训练说明](zhengxuan_gu/pinn_feasibility/README.md)。[按时刻统计的误差和负值数](zhengxuan_gu/pinn_feasibility/nonnegative/grouped_snapshots.csv) · [每个测试位置和种子的泛化结果](zhengxuan_gu/pinn_feasibility/conditional/results/heldout_by_seed.csv)

```sh
cd pinn_feasibility
python3 -B projection/check_projection.py --out reproduce/projection
python3 -B conditional/test_centers.py --out reproduce/conditional
python3 -B conditional/evaluate_centers.py reproduce/conditional
```

</details>

<details>
<summary>实验 8–10：重新生成对比表与测量首批查询成本</summary>

从仓库根目录开始。基础 R 和 Python 标准库即可从归档预测与计时数据重算误差和达标表。

```sh
cd report
Rscript --vanilla code/08-terminal-benchmark/run_classical.R archive
python3 code/08-terminal-benchmark/pinn_benchmark.py archive
Rscript --vanilla code/09-dimension-budget/run.R
Rscript --vanilla code/10-separable-convolution/run.R archive
```

以下命令均从 `report/` 运行。实验 8 的一维六种方法在 Apple M5 上用单线程 CPU 测量。实验 10 使用同一组六维查询点，在 CPU 上利用乘积初值进行卷积。重新计时需要 Rcpp、RcppArmadillo 和 C++17/OpenMP 工具链，一维 PINN 还需要 NumPy 和 PyTorch。输出路径应选择新的目录。[CPU 的计时范围与预热设置](report/code/08-terminal-benchmark/README.md) · [六维可分离卷积设置](report/code/10-separable-convolution/README.md)

```sh
Rscript --vanilla code/08-terminal-benchmark/run_classical.R rerun tmp/section6-classical
python3 code/08-terminal-benchmark/pinn_benchmark.py rerun tmp/section6-pinn
Rscript --vanilla code/10-separable-convolution/run.R rerun tmp/section6-convolution
```

实验 9 的正式测量使用 NVIDIA A100 40 GB，显式 Euler 和 PINN 在同一张卡上以双精度运行。全部正式配置耗时约 13.1 分钟，环境检查和小规模试算另计。用支持双精度的 CUDA 显卡、NumPy 和 CUDA 版 PyTorch 从头测量时，依次进行环境检查、试算和正式运行，最后验证记录并导出表格。[GPU 原始配置与环境](report/code/09-dimension-budget/autodl/formal/environment.json) · [正式运行时间记录](report/code/09-dimension-budget/autodl/formal/completion.json)

```sh
python3 code/high-dimension/run.py check tmp/section6-gpu/check --device cuda
python3 code/high-dimension/run.py pilot tmp/section6-gpu/pilot --device cuda
python3 code/high-dimension/run.py full tmp/section6-gpu/formal --device cuda
python3 code/high-dimension/verify_results.py tmp/section6-gpu/formal
Rscript --vanilla code/09-dimension-budget/run.R tmp/section6-gpu/formal tmp/section6-tables
```

</details>

## 分工

- **Guisheng Dai**：负责前两种解法——反向吸收随机游走（Monte Carlo）和 Gaussian 宽核直接卷积，包括 R 参考实现、Rcpp/RcppArmadillo 核心、OpenMP 并行、边界处理、正确性验证、精度与性能实验，以及对应报告和演示稿。全部工作独立放在 [`guisheng-dai/`](guisheng-dai/)。
- **zhengxuan_gu**：负责有限差分法和物理信息神经网络（PINN）。比较三种差分格式的精度与耗时，检验 PINN 的训练策略，并通过更换初值考察误差、解的非负性及对未见峰位置的预测能力。[个人实验与复现说明](zhengxuan_gu/README.md)

`idea.md` 是共同的项目设想。两部分工作应统一物理问题、参数、初边值、查询位置和误差定义，合作者可在自己的独立目录中继续开发。

## Guisheng Dai 的交付

- [实现与复现说明](guisheng-dai/README.md)
- [实验方案](guisheng-dai/numeric-experiment-plan.md)
- [实验报告 PDF](guisheng-dai/report/report.pdf)
- [可编辑演示稿](guisheng-dai/report/slides.pptx) · [演示稿 PDF](guisheng-dai/report/slides.pdf)
- [最终 OpenMP 实验记录](guisheng-dai/results/openmp-final-20261117/) · [测试日志](guisheng-dai/results/tests/)

运行前先进入该部分的工作目录：

```powershell
Set-Location guisheng-dai
```

随后按照该目录中的 README 安装依赖、编译和运行。R 层串行组织实验；C++ 求解器使用 OpenMP，正式实验默认 2 线程，性能比较 1/2/4 线程。若为 R 算法增加并行，则采用 R 多进程，不叠加嵌套并行。

## zhengxuan_gu 的交付

使用 R 调度单线程 Rcpp 求解器，比较显式 Euler、隐式 Euler 和 Crank–Nicolson。保存网格加密、重复计时、空间与时间误差分解，以及隐式格式的大时间步精度检查。

- [实现、复现与工具使用说明](zhengxuan_gu/method_3_finite_difference/README.md)
- [Word 实验说明](zhengxuan_gu/method_3_finite_difference/report/方法三_有限差分网格实验.docx)
- [网格精度与耗时图](zhengxuan_gu/method_3_finite_difference/results/figures/grid_comparison.png) · [原始结果与汇总](zhengxuan_gu/method_3_finite_difference/results/)
- [求解器测试](zhengxuan_gu/method_3_finite_difference/tests/test_solver.R)

运行前先进入 `zhengxuan_gu/method_3_finite_difference/`，按该目录的 README 安装依赖并执行测试与实验。

PINN 部分比较原始 Adam、继续 Adam 和 Adam 后接 L-BFGS，并考察软约束、硬约束及边界损失权重。更换初值的实验保留原光滑基准，加入中央窄峰、近左边界窄峰和中央有限光滑峰，在公共位置比较三种差分格式与 PINN 的精度、耗时及内部负值。

- [方法四的代码、模型和复现说明](zhengxuan_gu/method_4_pinn/README.md) · [Word 实验说明](zhengxuan_gu/method_4_pinn/report/方法四_PINN训练与精度实验.docx)
- [更换初值的对比实验](zhengxuan_gu/initial_function_comparison/README.md) · [Word 实验说明](zhengxuan_gu/initial_function_comparison/report/更换初始函数后的漂移扩散求解比较.docx)
- [三部分合并审阅版 Word](zhengxuan_gu/report/漂移扩散方程实验报告（有限差分与PINN合并审阅版）.docx)
- [个人实验总入口与运行顺序](zhengxuan_gu/README.md)

**一维 PINN 补充实验。** 对三个非负峰形初值，分别检验将已有预测中的负值截为零和在训练时将非负性写入输出公式的效果。另固定峰宽，在五个峰位置上共同训练一个网络，冻结权重后分别测试训练范围内、外的新位置。

- [补充实验代码、模型与复现步骤](zhengxuan_gu/pinn_feasibility/README.md) · [结果对比图](zhengxuan_gu/pinn_feasibility/figures/pinn_results.png)
- [非负约束前后的误差与负值统计](zhengxuan_gu/pinn_feasibility/nonnegative/grouped_snapshots.csv) · [未见峰位置的预测误差](zhengxuan_gu/pinn_feasibility/conditional/results/heldout_summary.csv)

各部分的工作分工、复用内容、工具使用与验证方式见对应目录的 README。

## 外部代码复用与 AI 工具使用声明

- **本人实现与复用范围区分**：本项目四类 PDE 核心求解器（`Rcpp` 三对角有限差分、`Rcpp` / `RcppArmadillo` 反向随机游走与奇延拓宽核卷积、`PyTorch` 硬约束/保非负 PINN 及多维双精度显式差分）均由两位成员围绕统一问题自主实现，未调用现成 PDE 求解器接口。OpenMP 循环调度与线程安全规范参考本课程课件 `openmp-basics.md` 与作业示例 `image-convolution-openmp.cpp`；C++ 端 L'Ecuyer-CMRG 递推按 R 源码 `src/main/RNG.c` 实现并与 R 随机流逐块核对；早期个人演示稿曾参考开源 CleanEasy Beamer 主题（保留原作者许可于对应 `template/LICENSE`）。
- **AI 工具使用与验证声明（覆盖全项目）**：两位成员在方案梳理、部分代码与绘图脚本编写、调试测试及文稿润色中使用了 AI 辅助工具（包括 ChatGPT、Codex 与 Gemini）。全部代码与实验结果均经严格独立验证：有限差分通过单步手算、零边界检查、稠密矩阵推进与半离散矩阵指数对照；随机游走与卷积通过 R 与 C++ 同随机流位级一致性（误差 `< 10^{-12}`）、小矩阵精确离散期望 $z$ 检验、串并行一致性及置零前边界残差（`2.5e-17`）核验；PINN 与跨初值/高维实验通过自动微分残差检查、正弦级数与镜像热核双独立参考解（互差 `2.39e-15`）、云端文件 SHA-256 校验以及从保存预测离线重算全部 RMSE 核验。两位成员均完整掌握并可解释提交的核心代码与实验结果。

## 本次整理

将 Guisheng Dai 的代码、文档、报告及原始数据封装到独立目录，保留随机状态与复现入口，并将旧批次放入 `guisheng-dai/results/archive/`。更新内容与验证记录见 [CHANGELOG.md](CHANGELOG.md)。缓存、临时文件及编译中间产物不纳入 Git。
