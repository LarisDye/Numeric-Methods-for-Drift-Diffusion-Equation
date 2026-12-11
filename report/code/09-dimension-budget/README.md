# 实验 9　固定相对误差时，升维需要多少时间和显存？

对同一维数，两种方法从相同初值出发，在终时刻 $T=0.5$ 回答同一批 4096 个区间内部或方盒内部的查询点。显式 Euler 求出整张网格后作多线性插值。PINN 在时空配点上训练后直接输入查询坐标。本次在 AutoDL 的单张 A100 上复测各配置，并用基础 R 对保存的双精度预测重新评分。[算例、网格与训练配置](../high-dimension/README.md) · [全部逐点预测](autodl/formal/runs/) · [计时和显存原始记录](autodl/formal/summary.csv)

## 规模和比较规则

- 先估算六维规则网格。每个方向分为 $N$ 段时，两张双精度网格需要 $16(N+1)^6$ 字节，走 $n=N^2/16$ 步共执行 $n(N-1)^6$ 次内部节点更新。$N=16$ 时两张网格约占 368.31 MiB。增加到 $N=32$ 时，仅两张网格就占 19.24 GiB，需更新约 568 亿次。$N=64$ 时两张网格已达 1.10 TiB。六维只运行 $N=8,16$，其余两档仅作资源估算。脚本在读取预测前先打印这张预算表。
- 训练预算取两个宽度均为 32 的隐藏层、1024 个固定时空配点和三个初始化种子（7、17、27）。每个网络完成 2000 步 Adam 后保存一次预测，再用 L-BFGS 精修并保存第二次预测。
- 对每次求解，在同一批独立测试点上计算相对 RMSE，即误差平方和与解析解平方和之比的平方根。主目标为 1%，六维另列 2% 作为阈值敏感性比较。PINN 的三个种子均满足阈值才算该训练阶段达标。每一方法从达标档位中选取首批 4096 个值耗时最短的一档。表中“未达标”限于已经测量的档位。
- 本次使用 NVIDIA A100 PCIe 40 GB。首批时间包含初始化、推进或训练以及查询。差分取五轮的耗时中位数，显存取五轮中最高的 PyTorch 已分配张量峰值。精修 PINN 的时间包括 Adam 与 L-BFGS 两个阶段，表中用三个种子各自首批时间和峰值显存的中位数。预测和误差来自相同测试点，不要求两个方法的实际误差恰好相等。[运行环境](autodl/formal/environment.json) · [差分测量](../high-dimension/fd_solver.py) · [网络测量](../high-dimension/pinn_solver.py)

## 结果

| 维数 | 相对 RMSE 目标 | 达标显式 Euler（首批时间，峰值显存） | 达标 PINN（首批时间，峰值显存） |
|---:|---:|---|---|
| 1 | 1% | $N=16$（1.29 ms，0.28 MiB） | Adam（22.57 s，22.31 MiB） |
| 2 | 1% | $N=32$（5.82 ms，0.54 MiB） | Adam 后精修（48.86 s，27.25 MiB） |
| 4 | 1% | $N=32$（12.37 ms，18.22 MiB） | Adam 后精修（74.55 s，36.08 MiB） |
| 6 | 1% | 预算内未达标 | 预算内未达标 |
| 6 | 2% | 预算内未达标 | Adam 后精修（103.04 s，46.50 MiB） |

在六维，$N=16$ 显式 Euler 耗时 51.88 ms，峰值显存 368.50 MiB，相对 RMSE 为 2.913%。精修 PINN 的三个种子分别得到 1.732%、1.950%、1.869%（按种子 7、17、27 排列）。全部正式配置共用时 13.1 分钟。检查和试算另行记录。[初边值与残差检查](autodl/check/checks.json) · [试算](autodl/pilot/summary.csv) · [正式运行起止记录](autodl/formal/completion.json)

[全部 20 档候选配置](results/candidates.csv) · [逐方法达标结果](results/selected.csv)

## 复现

从 `report/` 目录运行。第一条用基础 R 直接从 NPZ 归档读取坐标、解析值和预测，在四个维数重新计算解析解和 36 条预测记录的误差，再从计时表中筛选达标配置。第二条同时导出结果表，最后一个参数指定新目录。

```sh
Rscript --vanilla code/09-dimension-budget/run.R
Rscript --vanilla code/09-dimension-budget/run.R code/09-dimension-budget/autodl/formal tmp/dimension-budget
```

若要复核前次 A100 归档，可显式指定其目录，例如从 `report/` 执行 `Rscript --vanilla code/09-dimension-budget/run.R code/high-dimension/results/formal`。[前次正式记录](../high-dimension/results/formal/summary.csv)

`candidates.csv` 中的 `median_relative_rmse` 和 `max_relative_rmse` 为比值，乘以 100 得百分数。`first_batch_seconds` 是首批总秒数，`query_seconds` 是其中的查询秒数，`peak_MiB` 是峰值显存。`selected.csv` 额外给出误差阈值 `target` 和达标标记 `qualified`。如需在 GPU 上重新测量，可按[上游复现说明](../high-dimension/README.md)运行 `run.py full`，再把新生成的正式记录目录作为本脚本的第一个参数。模型训练与数值推进需要 GPU，重算本表只需基础 R。
