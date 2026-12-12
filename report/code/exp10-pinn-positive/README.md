# 实验 10　局部峰形初值与 PINN 的非负性

对应论文第 5.3 节、图 6 和表 8。顾正煊的 `initial_function_comparison/` 和 `pinn_feasibility/` 中的截零、非负训练程序及原始记录收在同一实验目录。随附原差分求解器和 PINN 训练核心，单独复制本目录即可运行。全部命令从 `report/` 执行。

## 核对论文数字

只需 Python 3 标准库。入口从差分、原硬约束 PINN 和非负 PINN 的逐点预测重新计算误差，并核对截零前后的结果。此命令不写入归档。

```sh
python3 code/exp10-pinn-positive/run.py archive
```

令漂移系数为 0.2，扩散系数为 0.05，区间两端取零。在 $x_j=j/64$ 的 63 个内点上，对照独立计算的参考解。下表列出 $T=0.5$ 时的绝对 RMSE。差分取 $N=64$、$n=256$。两个网络各自取种子 7、17、27 的误差中位数。最后一列统计 $t=1/32$ 时至少有一个内点低于 $-10^{-8}$ 的运行次数。

| 初值 | 显式 Euler | CN | 原硬约束 PINN | 非负 PINN | 负值运行数 |
|---|---:|---:|---:|---:|---:|
| 光滑基准 | 1.58e-5 | 4.16e-5 | 1.58e-5 | 1.86e-5 | 0/3 → 0/3 |
| 中央窄峰 | 5.53e-5 | 4.42e-5 | 2.69e-3 | 6.97e-4 | 3/3 → 0/3 |
| 近左边界窄峰 | 4.08e-5 | 4.61e-5 | 2.03e-3 | 1.45e-3 | 3/3 → 0/3 |
| 中央紧支撑峰 | 5.40e-5 | 4.34e-5 | 5.20e-3 | 1.30e-3 | 3/3 → 0/3 |

对中央窄峰，先保持网络不变，仅把负预测置零，早期 RMSE 中位数从 0.00383 降到 0.00263。表中非负 PINN 一列采用另一项试验，在训练前就将非负条件写入输出，重新训练每个网络。

## 从头运行

需要 Python 3.12、NumPy、SciPy、pandas、PyTorch、R、Rcpp 和支持 C++11 的编译器。原模型在 Apple M3 上使用双精度、单线程 CPU 训练，版本见[环境与训练参数](initial_function_comparison/results/pinn/settings.json)。新运行的耗时和优化器的迭代轨迹可能随环境变化。

```sh
python3 -m pip install numpy==1.26.4 scipy==1.13.1 pandas==2.2.2 torch==2.10.0
Rscript --vanilla -e 'install.packages("Rcpp", repos="https://cloud.r-project.org")'
python3 code/exp10-pinn-positive/run.py rerun tmp/pinn10
python3 code/exp10-pinn-positive/run.py archive tmp/pinn10
```

[运行入口](run.py)将求解代码复制到尚不存在的输出目录，按下列顺序运行，最后核验新数据。原始模型和预测保留在实验目录中。

1. 用[四种初值](initial_function_comparison/src/profiles.py)生成两套初始网格，用正弦展开和镜像热核分别求解并[核对参考值](initial_function_comparison/results/reference/checks.csv)。
2. 在 64、128 段网格上运行[三种差分格式](initial_function_comparison/scripts/run_fd.R)，按相同坐标记录预测。用固定的 1024 个内部配点和两个宽度为 32 的隐藏层训练[原硬约束网络](initial_function_comparison/scripts/run_pinn.py)。每个种子先运行 2000 步 Adam，再用 L-BFGS 精修至多 400 次。[终态误差和计时](initial_function_comparison/results/terminal_comparison.csv)
3. 对旧预测[逐点截零](pinn_feasibility/projection/check_projection.py)，核对[三个时刻的误差](pinn_feasibility/projection/results/summary.csv)。使用相同的训练预算[重训非负网络](pinn_feasibility/nonnegative/positivity_trial.py)，比较[逐时刻误差与负值数](pinn_feasibility/nonnegative/grouped_snapshots.csv)和[独立网格上的结果](pinn_feasibility/nonnegative/grouped_checks.csv)。两批训练记录分别位于 `positive/` 和 `positive_other/`。

## 可选测试与绘图

以下命令核对参考解和初值，重载中央窄峰的一个非负模型，并从归档重绘[图 6](initial_function_comparison/results/figures/report_profiles.png)。可给绘图程序增加 `--results tmp/pinn10/initial_function_comparison/results` 改用本机重训结果。

```sh
python3 -m pip install pytest matplotlib
p=code/exp10-pinn-positive
python3 -m pytest -q "$p/initial_function_comparison/tests"
python3 "$p/pinn_feasibility/nonnegative/predict_checkpoint.py" \
  --project "$p/initial_function_comparison" \
  "$p/pinn_feasibility/nonnegative/positive/center-7-positive.pt" 0.17 0.03125
python3 "$p/initial_function_comparison/scripts/plot_report_profiles.py" \
  --output tmp/pinn-profiles.png
```

[补充合图程序](pinn_feasibility/scripts/plot_report_results.py)还读取[实验 11 的逐位置误差](../exp11-pinn-centers/results/heldout_by_seed.csv)。该程序只调整了读取实验 11 的相对路径，绘制这张跨实验图时需要保留两个相邻目录。
