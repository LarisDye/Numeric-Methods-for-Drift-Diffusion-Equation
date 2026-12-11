# 一维终态的七点查询

比较反向随机游走、直接高斯卷积、显式 Euler、隐式 Euler、Crank–Nicolson（CN）和 PINN 在相同误差要求下的时间与内存。本例沿用报告的一维方程，取 $a=0.2$、$D=0.05$、$T=0.5$、$f_0(x)=e^{-2x}\sin(\pi x)$，两端固定为零。所有方法返回 $x=j/8$（$j=1,\ldots,7$）处的终态值。解析解只用于事后评分。机器为配备 24 GB 内存的 Apple M5，CPU 单线程运行。

## 达标条件与规模

在七个位置计算绝对空间 RMSE，分别以 $10^{-2}$ 和 $10^{-4}$ 为上限。每种方法在其已测配置中选达标且耗时中位数最小的一档。随机游走和 PINN 使用种子 7、17、27，要求三个种子分别达标。表中 $M$ 是每个查询点的路径数。

| 方法 | 候选配置 |
|---|---|
| 显式 Euler | $(N,n)=(8,4),(16,16),(32,64),(64,256)$ |
| 隐式 Euler | $(N,n)=(8,8),(16,16),(32,64),(64,256)$ |
| CN | $(N,n)=(8,4),(16,8),(32,16),(64,32)$ |
| 卷积 | $(N,c)=(8,2),(8,3),(8,4),(16,4),(32,4)$，每侧窗口取 $\lceil c\sqrt{2DT}N\rceil$ 格 |
| 随机游走 | $(N,n)=(8,8)$，取 $M=256,1024,4096$。另取 $(16,32)$、$M=16384$ |
| PINN | 以两种训练预算分别训练三个初始网络，见 [PINN 实现、训练与核验](pinn_readme.md) |

所有 $N$ 都是 8 的倍数，查询点恰好落在网格上。显式格式的扩散权重 $D(T/n)N^2=0.4$，随机游走的对应权重为 0.2，两者都满足概率非负条件。差分最多推进 $64\times256$ 个网格位置，最大卷积窗口为 59 个权重。随机游走最重的单次求解至多模拟 $7\times16384\times32=3{,}670{,}016$ 步，触边会提前停止。

## 计时与内存

R 调度原项目的三个 C++ 求解器。随机游走使用 R 的 L’Ecuyer-CMRG 随机流逐条生成路径，卷积使用 Armadillo 的串行窗口内积，隐式 Euler 和 CN 在一次求解中复用同一份三对角分解。每次计时重新创建网格和初值数组，完成推进、路径模拟或核输入准备，并返回七个查询值。[差分核心](../baselines/finite-difference/solver.cpp) · [游走核心](../shared/src/random_walk.cpp) · [卷积核心](../shared/src/gaussian_convolution.cpp)

每档配置先在独立的 R 进程中计算并保存预测，再校准每批调用次数（批耗时目标 12 毫秒，上限 1024 次），用单调时钟记录 7 批，以每批平均单次耗时的中位数代表该配置。游走轮换三个种子，每次计时包含随机流初始化。编译、包加载、解析评分和文件读写在计时区间外。进程峰值 RSS 通过系统的 `getrusage` 在取得预测后、批量计时前读取，包含解释器、相应库和求解时分配的内存。PINN 也记录进程峰值 RSS，计时包含从训练准备到首批七点前向预测。时间单位为毫秒，RSS 单位为 MiB。

## 复现

在报告的 `report/` 目录执行。核验已保存的结果仅需基础 R 和 Python 标准库。

```sh
Rscript --vanilla code/08-terminal-benchmark/run_classical.R archive
python3 code/08-terminal-benchmark/pinn_benchmark.py archive
```

R 脚本从逐点结果重算每档各个种子的 RMSE，检查批计时中位数，并针对两个门槛列出各方法最快的达标配置。新测量使用 Rcpp、RcppArmadillo、C++17 编译器和 OpenMP 开发环境。峰值 RSS 采集支持 macOS 和 Linux。为使每个配置复用同一编译缓存，父进程先编译内核，再为各个配置启动独立测量进程。下面的 R 命令写入新目录。PINN 的复跑命令和依赖见其说明。[R 环境与 OpenMP 安装说明](../README.md)

```sh
Rscript --vanilla code/08-terminal-benchmark/run_classical.R rerun output/six-methods-terminal
```

经典方法、卷积和随机游走共 21 个配置。[配置、RMSE、耗时和 RSS](archive/classical-results.csv) · [逐点预测](archive/classical-predictions.csv) · [逐轮计时](archive/classical-timings.csv) · [R 与包版本](archive/classical-environment.txt) · [PINN 原始记录](pinn_results.csv)
