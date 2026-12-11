# 实验 10　有可分离初值时，六维卷积需要多大的网格？

本实验用六维卷积回答[实验 9](../09-dimension-budget/README.md)中相同的 4096 个终态查询。我们读取同一份双精度查询坐标和参考值，沿用相对 RMSE 的 1% 和 2% 两个门槛。终时刻 $T=0.5$，每个方向的漂移系数为 $0.2/6$、扩散系数为 $0.05/6$，方盒 $[0,1]^6$ 各面上的边界值为零。[本次 AutoDL 复测的查询点与参考值](../09-dimension-budget/autodl/formal/test_d6.npz) · [初值与方程](../high-dimension/problem.py)

## 为什么只需存一张一维表？

设 $g(x)=e^{-2x}\sin(\pi x)$，$A=\max_{[0,1]}g$。该六维初值为 $A\prod_{r=1}^6[g(x_r)/A]$，各轴的算子也相同。只要求出以 $g$ 为初值的一维终态 $v(x,T)$，便有

$$
u(\boldsymbol x,T)=A\prod_{r=1}^6\frac{v(x_r,T)}{A}.
$$

程序在一维网格上采样 $g$，用第 4 节的奇延拓卷积内核计算全部 $N+1$ 个终态节点值，截断半径取 $c=6$ 个标准差。对每个六维查询点，分别在六个坐标处对这张表作线性插值，再将六个因子相乘。这与对对应的乘积网格作多线性插值等价。求解器只使用初值和方程系数，终态解析值留到求解完成后评分。这个简化依赖于初值的乘积结构。只有高斯核可分离而初值一般地耦合各个坐标时，应按全网格或直接求积的存储与运算量另行估算。[卷积实现](../shared/src/gaussian_convolution.cpp) · [逐轴计算的成本推导](../../theory/02-computational-cost.md)

## 规模与测量

每轴依次取 $N=8,16,24,32,64$。在最大的 $N=64$ 档，半核宽 $K=\lceil 6N\sqrt{2(0.05/6)T}\rceil=36$，终态表只有 65 个双精度数，另有 73 项核权重、137 项延拓数据和一维工作数组。计算整批结果时，$4096\times6$ 个输入坐标共占 192 KiB，4096 个输出值占 32 KiB，沿一个方向计算插值只需要长度为 4096 的临时向量。总工作存储为 $O(N+K+Qd)$，各档都在同一台 24 GB 内存的 Apple M5 上以 CPU 单线程运行。

每个网格使用独立的 R 进程。先完成一次求解并读取进程峰值 RSS，再校准每批次数至约 25 毫秒，记录九批平均单次耗时，报告其中位数。每次计时从准备一维初值和核权重到返回全部六维查询值，编译、加载库、读取测试集、解析评分和写文件在计时区间外。RSS 使用与实验 8 相同的系统接口，包含 R、数值库、查询坐标和求解工作区。实验 9 的显存指标测量 GPU 已分配张量，硬件和统计范围均与此处的 CPU 进程 RSS 不同。[进程内存与单调时钟](../08-terminal-benchmark/process_metrics.cpp) · [运行环境](archive/environment.txt)

| 每轴段数 $N$ | 六维相对 RMSE | 首批 4096 点（毫秒） | 进程峰值 RSS（MiB） |
|---:|---:|---:|---:|
| 8 | 11.1924% | 0.262 | 83.61 |
| 16 | 2.8870% | 0.267 | 83.61 |
| 24 | 1.3250% | 0.265 | 83.67 |
| 32 | 0.7563% | 0.265 | 83.88 |
| 64 | 0.1850% | 0.269 | 83.69 |

在已测配置中，1% 门槛下最快的一档为 $N=32$，2% 门槛下为 $N=24$。这两档的测量中位数相差不到 0.001 毫秒；加密一维表带来的主要变化是查询误差下降。[完整精度与耗时](archive/configurations.csv) · [单轮计时](archive/timings.csv) · [各网格终态因子表](archive/profiles.csv)

## 复现

从 `report/` 执行。第一条仅需基础 R，从保存的因子表用 `approx` 独立完成插值，再与六维测试集逐点比较，并核对归档误差、计时中位数和达标配置。CPU 测量使用实验 9 同一随机种子生成的查询坐标。[前次六维查询点与参考值](../high-dimension/results/formal/test_d6.npz)

```sh
Rscript --vanilla code/10-separable-convolution/run.R archive
```

第二条从初值重新卷积并计时，在指定的新目录生成结果。R 环境需安装 Rcpp、RcppArmadillo，并配备支持 C++17 和 OpenMP 的编译工具链以构建共享内核。测量阶段调用串行卷积。峰值 RSS 采集支持 macOS 或 Linux。第三条复核刚生成的记录。[编译环境说明](../README.md)

```sh
Rscript --vanilla code/10-separable-convolution/run.R rerun tmp/convolution-6d
Rscript --vanilla code/10-separable-convolution/run.R archive tmp/convolution-6d
```
