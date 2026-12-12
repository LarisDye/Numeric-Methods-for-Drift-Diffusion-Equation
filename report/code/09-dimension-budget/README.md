# 实验 13　同一误差上限下，升维需要多少时间和内存？

显式 Euler、全网格高斯卷积和 PINN 都求 $T=0.5$ 时单位方盒内部相同的 4096 个值。每个方向的漂移和扩散系数分别为 $0.2/d$、$0.05/d$，边界为零。测试点由种子 102026 生成，独立于训练。三个求解器只使用方程、初值、边界和查询坐标。解析终态用于计算相对 RMSE，即误差平方和与解析值平方和之比的平方根。[方程、初值与测试点](../high-dimension/problem.py) · [测量入口](run_comparison.py)

本实验覆盖一、二、四、六维。论文第 6.2 节采用 Apple M5 的结果。下文 A800 的测量为补充对照。中文草稿中的[十二维实验](../10-coupled-memory/README.md)采用不同的初值、查询点数和训练设置，单独核验。

## 求解与预算

| 空间维数 | 显式 Euler 与全网格卷积每轴段数 $N$ | 最大网格的节点数 |
|---:|---|---:|
| 1 | 8、16、32、64 | 65 |
| 2 | 8、16、32 | 1089 |
| 4 | 8、16、32 | 1185921 |
| 6 | 8、16、20 | 85766121 |

- 显式 Euler 取 $n=N^2/16$ 步，总扩散权重 $D(T/n)N^2=0.4$。每步只更新内部节点，最大配置共执行 $25\times19^6=1{,}176{,}147{,}025$ 次内部节点更新。[显式 Euler 与多线性插值](../high-dimension/fd_solver.py)
- 卷积沿每个方向做一次一维高斯求积，取半核宽 $K=\lceil6N\sqrt{0.05/d}\rceil$。把跨界的项按奇延拓折回，乘上消去和恢复漂移的指数因子，形成一维矩阵。每次矩阵乘法让处理完的轴转到最后，经过 $d$ 次后恢复原有轴序。整个过程轮换两张完整网格，最后调用与 Euler 相同的插值函数。[卷积求解器](convolution_solver.py)
- 两张双精度网格共需 $16(N+1)^d$ 字节。六维 $N=16,20,32$ 时分别约为 368 MiB、1.28 GiB、19.24 GiB。启动前检查两层网格不超过 2 GiB、单次 Euler 求解不超过 15 亿次内部节点更新。CUDA 运行还检查可用显存至少为 4 GiB，留出库、查询和工作区所需空间。
- PINN 采用两个各有 32 个 tanh 单元的隐藏层，固定 1024 个配点（种子 2026），网络初始化种子为 7、17、27。每次训练在 2000 步 Adam 后和 L-BFGS 精修后各保存一次预测。精修最多 400 次迭代，计入前面的训练成本。[硬约束网络和训练](../high-dimension/pinn_solver.py)

## 计时和判定

两轮测量均用双精度 PyTorch。每档网格或每个训练种子使用独立进程，测量从准备输入或模型到首次返回全部查询值的时间。启动解释器、加载库、生成测试集、预热、误差评分和写盘在计时区间外。网格法取五轮耗时的中位数。PINN 按阶段比较，要求三个种子都达到上限，耗时与峰值内存分别取三者的中位数。

### Apple M5 单线程

笔记本配有 24 GB 统一内存。CPU 的峰值 RSS（`peak_rss`）计入运行环境，两个训练阶段共享该种子整个进程的峰值。[测量环境和源码指纹](comparison/environment.json) · [逐次结果](comparison/summary.csv) · [预测与分项计时](comparison/runs/)

每个维数先比较 1% 误差上限，六维另比较 2% 和 3%。每种方法取实际测量且达标的配置中首批耗时最短者。下表中各格依次为首批耗时与进程峰值 RSS。[全部 34 档候选配置](results/candidates.csv) · [按误差上限筛选的配置](results/selected.csv)

| 维数 | 相对 RMSE 上限 | 显式 Euler | 全网格高斯卷积 | PINN |
|---:|---:|---:|---:|---:|
| 1 | 1% | 0.099 ms / 188 MiB | 0.080 ms / 189 MiB | 3.60 s / 263 MiB |
| 2 | 1% | 0.567 ms / 188 MiB | 0.126 ms / 189 MiB | 7.39 s / 275 MiB |
| 4 | 1% | 127.44 ms / 208 MiB | 2.82 ms / 209 MiB | 13.55 s / 277 MiB |
| 6 | 1% | 预算内未达标 | 预算内未达标 | 预算内未达标 |
| 6 | 2% | 4.98 s / 1534 MiB | 0.417 s / 1535 MiB | 21.02 s / 293 MiB |
| 6 | 3% | 0.766 s / 573 MiB | 0.142 s / 574 MiB | 21.02 s / 293 MiB |

六维相对 RMSE 上限为 2% 时，显式 Euler 和卷积均需每轴分 20 段，误差分别为 1.867% 和 1.852%。精修 PINN 三个种子的误差为 1.660%、1.890%、1.918%，峰值 RSS 中位数约为两种全网格方法的五分之一。全网格卷积首批耗时最短。

### A800 单卡

在 NVIDIA A800-SXM4-80GB 上使用 Python 3.12.3、NumPy 2.3.2、PyTorch 2.8.0 和 CUDA 12.8，沿用同一组测试坐标、网格与种子。计时前后同步 CUDA。每格依次列出首批耗时和已分配张量的峰值显存（`cuda_allocated`）。网格法取五轮中最大的显存峰值。此值不含框架预留但尚未分配给张量的空间，也不含主机内存。[试算记录](a800/pilot/summary.csv) · [正式测量环境](a800/formal/environment.json) · [逐次结果](a800/formal/summary.csv) · [逐点预测](a800/formal/runs/)

| 维数 | 相对 RMSE 上限 | 显式 Euler | 全网格高斯卷积 | PINN |
|---:|---:|---:|---:|---:|
| 1 | 1% | 0.909 ms / 0.28 MiB | 0.752 ms / 8.41 MiB | 31.75 s / 22.31 MiB |
| 2 | 1% | 4.50 ms / 0.54 MiB | 0.843 ms / 8.67 MiB | 59.46 s / 27.25 MiB |
| 4 | 1% | 9.55 ms / 18.22 MiB | 1.08 ms / 26.36 MiB | 74.28 s / 36.08 MiB |
| 6 | 1% | 预算内未达标 | 预算内未达标 | 预算内未达标 |
| 6 | 2% | 247.85 ms / 1308.88 MiB | 10.13 ms / 1317.00 MiB | 98.20 s / 46.50 MiB |
| 6 | 3% | 41.86 ms / 368.50 MiB | 4.03 ms / 376.63 MiB | 98.20 s / 46.50 MiB |

六维时，精修 PINN 三个种子的相对 RMSE 依次为 1.732%、1.950%、1.869%。在 2% 的误差要求下，两种网格法的峰值显存都约为 PINN 的 28 倍。若要判断继续升维后是否还放得下网格，可见[十二维补充实验的误差和存储下界](../10-coupled-memory/README.md)。[全部候选配置](a800/results/candidates.csv) · [达标配置](a800/results/selected.csv)

## 复现

在 `report/` 目录运行。以下两条命令只需基础 R，第一条直接核对归档，第二条还把表格导出到一个新目录。程序读取逐点双精度预测，重算解析值和 50 组误差，检查配置、步数和核宽。

```sh
Rscript --vanilla code/09-dimension-budget/run.R
Rscript --vanilla code/09-dimension-budget/run.R code/09-dimension-budget/comparison tmp/dimension-tables
```

从头运行需要 macOS 或 Linux、Python 3.10 及以上、NumPy 和 PyTorch。本轮使用 Python 3.12、NumPy 2.3.5 和 PyTorch 2.8.0。先对六维 $N=16$ 做一次显式 Euler、一次卷积和一个种子的小规模训练，随后在新目录启动正式测量。正式测量按配置保存 JSON 和 NPZ。若被中断，用原命令继续时会核对环境和源码指纹，跳过已完整保存的配置。

```sh
python3 code/09-dimension-budget/run_comparison.py pilot tmp/three-pilot --device cpu
python3 code/09-dimension-budget/run_comparison.py full tmp/three-full --device cpu
Rscript --vanilla code/09-dimension-budget/run.R tmp/three-full tmp/three-tables
```

要核对 A800 归档，只需运行下列第一条命令。后三条在支持 CUDA 的 PyTorch 环境中重新试算、正式测量并导出达标表。

```sh
Rscript --vanilla code/09-dimension-budget/run.R code/09-dimension-budget/a800/formal
python3 code/09-dimension-budget/run_comparison.py pilot tmp/three-gpu-pilot --device cuda
python3 code/09-dimension-budget/run_comparison.py full tmp/three-gpu-full --device cuda
Rscript --vanilla code/09-dimension-budget/run.R tmp/three-gpu-full tmp/three-gpu-tables
```

前次 A100 的双方法测量可单独运行 `Rscript --vanilla code/09-dimension-budget/run.R code/09-dimension-budget/autodl/formal` 复核。[前次 A100 环境](autodl/formal/environment.json) · [前次双方法记录](autodl/formal/summary.csv)

`candidates.csv` 中的 `median_relative_rmse` 和 `max_relative_rmse` 为比值，乘以 100 即为百分数。`first_batch_seconds` 为首批总耗时，`query_seconds` 为其中的查询耗时，`peak_MiB` 为峰值内存或显存。`selected.csv` 另列误差上限 `target` 和达标标记 `qualified`。时间均以秒记录。
