# 漂移扩散方程的数值求解与计算成本比较

[阅读论文](report.pdf) · [团队展示](slides.pdf) · [实验索引和统计口径](code/README.md) · [GitHub 仓库与完整复现命令](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation)

本目录包含正式论文、源文件和复现论文表 1 所列 14 项实验的材料。单独复制本目录即可核验归档。论文以 `report.tex` 为准，`report-draft.md` 是早期草稿。[游走与卷积分稿](presentation/slides.pdf)仅供实验 1–7 的页码索引使用。

**论文与实验代码的最终 commit ID**　[`ffc715cfa03e0cfe4cb23c23efc749138973d435`](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/commit/ffc715cfa03e0cfe4cb23c23efc749138973d435)

## 分工

- 戴桂升负责反向随机游走、奇延拓卷积、R 与 C++ 对照、OpenMP 并行和性能实验，并整理多维显存与跨方法比较。
- 顾正煊负责三种差分格式、网格加密与误差分解、一维 PINN 训练、初值与非负约束实验和未见峰位置预测。

## 在本目录核对结果

先运行一个基础 R 示例。实验 1 的两项检查均应输出 `TRUE`，十批均值相对离散期望的标准化偏差约为 0.05029。装好 Rcpp 和 OpenMP 后，可用第二条命令重新抽取 10 批路径。

```sh
Rscript --vanilla code/01-walk-check/run.R archive
Rscript --vanilla code/01-walk-check/run.R rerun tmp/check
```

完整归档核验只需基础 R、Python 3.12 和 NumPy，无需 GPU。原预测、训练权重、种子和逐轮计时与实验脚本一同保存。以下命令使用 macOS 或 Linux 终端。

```sh
python3.12 -m venv tmp/verify
. tmp/verify/bin/activate
python3 -m pip install numpy==2.3.5
(
  set -e
  for f in code/0[1-7]-*/run.R code/exp14-*/run.R; do
    Rscript --vanilla "$f" archive
  done
  python3 code/high-dimension/verify_results.py code/high-dimension/results/formal
  for f in code/exp*/run.py; do
    python3 "$f" archive
  done
  Rscript --vanilla code/08-terminal-benchmark/run_classical.R archive
  python3 code/08-terminal-benchmark/pinn_benchmark.py archive
  Rscript --vanilla code/09-dimension-budget/run.R
)
deactivate
```

## 从头重跑

按原硬件依次重跑约需 30–45 分钟，不含安装与排队。完整命令见论文附录 B 和[各实验说明](code/README.md)。按论文编号查找，实验 12、13 的目录保留原始编号 08、09。十二维及 A800 记录是补充材料。

| 实验 | 原环境与运行条件 |
|---|---|
| 1–7 | i7-11800H，R 4.6.1，Rcpp 1.1.2，RcppArmadillo 15.6.0-1，C++17 和 OpenMP |
| 8 | Linux，A100 40 GB，PyTorch 2.8.0+cu128，NumPy 2.3.2 |
| 9–11、14 | M3，R 4.4.2，Rcpp 1.1.1，C++11，PyTorch 2.10.0，NumPy 1.26.4，SciPy 1.13.1，pandas 2.2.2 |
| 12、13 | M5，R 4.6.2，Rcpp 1.1.2，RcppArmadillo 15.8.0.1，PyTorch 2.8.0，NumPy 2.3.5 |

例如，下面的命令安装 R 依赖、测试差分求解器并重算附录 A。请使用新的输出目录。

```sh
Rscript --vanilla -e 'install.packages(c("Rcpp","RcppArmadillo"), repos="https://cloud.r-project.org")'
Rscript --vanilla code/exp14-fd-refinement/tests/test_solver.R
Rscript --vanilla code/exp14-fd-refinement/run.R rerun tmp/fd14
```

## 编译与图表

使用带 XeLaTeX、ctex、Fandol、fancyvrb 和 latexmk 的 TeX Live。在本目录运行以下命令，生成 `tmp/pdf/report.pdf`。论文所用图片均随目录提供。

```sh
mkdir -p tmp/pdf
latexmk -xelatex -interaction=nonstopmode -halt-on-error -outdir=tmp/pdf report.tex
```

图 1、5 由 [R 绘图脚本](make_theory_figures.R)生成，图 2 为[静态示意图](figures/backward-walk-paths.png)。图 3、4、6 的重绘说明分别见[实验 2](code/02-walk-samples/README.md)、[实验 4](code/04-walk-grid-cost/README.md)和[实验 10](code/exp10-pinn-positive/README.md)。

## 资料来源与 AI 声明

初值、训练配点与测试点均由程序生成。求解器、并行实现与比较程序由小组围绕同一方程编写。OpenMP 调度和线程安全参考课程的 `openmp-basics.md` 与 `image-convolution-openmp.cpp`，随机数递推参考 R 源码 `src/main/RNG.c`。模型和理论依据见论文参考文献。早期演示模板来自 Jose Paulo Marchezi 的 CleanEasy Beamer 主题，[原许可](https://github.com/LarisDye/Numeric-Methods-for-Drift-Diffusion-Equation/blob/main/guisheng-dai/report/template/LICENSE)随历史稿保留。

全项目使用 ChatGPT、Codex 和 Gemini 辅助方案讨论、代码、绘图、调试、分析与文稿整理。验证包括小网格手算、R 与 C++ 同流对照、串并行一致性、独立参考解与自动微分测试、模型重载及逐点重算误差。
