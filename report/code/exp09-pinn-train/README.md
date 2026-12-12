# 实验 9　一维 PINN 的初边值约束和优化器

本实验对应论文第 5.2 节，比较两种约束方式，并在相同的追加梯度计算次数下比较继续 Adam 与改用 L-BFGS。顾正煊的 `zhengxuan_gu/method_4_pinn/` 中的训练程序、绘图程序、测试和归档结果均原样复制到此目录。[运行入口](run.py)负责选择归档核验或重新训练，单独复制本文件夹即可运行。

## 从归档核对论文

以下命令均从 `report/` 目录执行。核验只需 Python 3 标准库。

```sh
python3 code/exp09-pinn-train/run.py archive
```

程序读取[时空预测](results/spacetime_predictions.npz)的终态值，以 4 个网格间距为步长取样，去掉两个端点，得到 $x_j=j/64$，$j=1,\ldots,63$。逐点与解析解 $u(x,t)=e^{-2x-(0.05\pi^2+0.2)t}\sin(\pi x)$ 比较，重算 18 组终态绝对 RMSE。随后核对[逐次测量](results/metrics.csv)中的训练时间与追加梯度次数。表中两列分别取三个初始化种子的中位数，累计训练耗时只包括优化过程。

| 训练方案 | 终态绝对 RMSE | 累计训练耗时（秒） |
|---|---:|---:|
| 软约束，Adam | 5.96 × 10⁻³ | 3.95 |
| 硬约束，Adam | 5.51 × 10⁻⁴ | 4.87 |
| 硬约束，继续 Adam | 3.93 × 10⁻⁴ | 6.10 |
| 硬约束，Adam 后用 L-BFGS | 1.58 × 10⁻⁵ | 6.29 |

## 重新训练

[原测量环境](results/experiment.json)为 Apple M3 单线程 CPU、双精度、Python 3.12.7、NumPy 1.26.4 和 PyTorch 2.10.0。重新训练只需 NumPy 和 PyTorch。请指定尚不存在的输出目录，程序会在完成训练后自动核验。不同设备和软件版本可能使线搜索步数、误差和耗时发生变化。

```sh
python3 -m pip install numpy==1.26.4 torch==2.10.0
python3 code/exp09-pinn-train/run.py rerun tmp/pinn9
python3 code/exp09-pinn-train/run.py archive tmp/pinn9
```

[求解器](src/pinn.py)使用两个各有 32 个 tanh 单元的隐藏层。种子 2026 固定 1024 个内部配点、128 个初值点和每端 64 个边界时刻。软约束将三项均方损失等权相加，硬约束通过输出公式满足初值和边界，只最小化方程残差的均方。

[训练脚本](scripts/run_experiments.py)用种子 7、17、27 分别初始化网络，先以学习率 0.001 进行 2000 步 Adam，再复制权重进行至多 400 次 L-BFGS 迭代。保留原 Adam 状态的分支按线搜索实际追加的全批量梯度次数继续训练。归档中硬约束的追加次数依次为 432、509、533。完整运行还比较[软约束边界权重](results/boundary_weights.csv)，记录[训练损失](results/loss_history.csv.gz)、[查询耗时](results/query_timings.csv)、[种子 7 的终态预测](results/terminal_seed7.csv)和[精修模型](results/hard_seed7.pt)。

## 可选的测试和绘图

完成上述重训后，可运行[单元测试](tests/test_pinn.py)，再用[绘图脚本](scripts/plot_results.py)在 `tmp/pinn9/figures/` 生成[基线曲线](results/figures/baseline_terminal.png)和[优化器比较图](results/figures/optimizer_comparison.png)。原图使用宋体和 Times New Roman。

```sh
python3 -m pip install pytest matplotlib
python3 -m pytest -q code/exp09-pinn-train/tests
python3 code/exp09-pinn-train/scripts/plot_results.py --results tmp/pinn9
```
