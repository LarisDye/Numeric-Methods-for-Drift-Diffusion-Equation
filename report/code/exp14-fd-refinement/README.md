# 实验 14　经典差分格式的网格加密与误差分解

对应中文论文附录 A。顾正煊的原始实验程序、测试和数据复制自仓库的 `zhengxuan_gu/method_3_finite_difference/`，另附[核验与重跑入口](run.R)。以下命令均从 `report/` 运行。

## 核对论文结果

只需基础 R。程序从各网格的[逐点预测](results/terminal_profiles.csv)和[九轮批计时](results/timings.csv)重算内部点 RMSE、单次求解耗时中位数，并与[联合加密表](results/grid_summary.csv)核对。原表时间为毫秒，终端和论文均用微秒。随后利用空间算子的特征值，分别按矩阵指数和各时间格式的放大因子复算[误差分解](results/time_refinement.csv)与[大步长误差](results/large_step_check.csv)。

```sh
Rscript --vanilla code/exp14-fd-refinement/run.R archive
```

取 $a=0.2$、$D=0.05$、$T=0.5$，区间两端为零，初值为 $e^{-2x}\sin(\pi x)$。三种格式共用中心空间差分。联合加密取 $N=16,32,64,128$，时间步数 $n=N^2/16$。固定 $N=64$ 时，显式 Euler 在 $n=256$ 下有 56 个内部点的时间与空间误差符号相反。将步数加倍，时间误差减小，抵消也随之减弱，总 RMSE 从 $1.58\times10^{-5}$ 增至 $1.95\times10^{-5}$。只走 4 步时，CN 和隐式 Euler 的 RMSE 分别为 $1.39\times10^{-5}$ 和 $3.05\times10^{-3}$。

## 从头求解和计时

需要 R、Rcpp 及支持 C++11 的编译器。若缺少 Rcpp，可在 R 中运行 `install.packages("Rcpp")`。先运行[单步、边界、稠密矩阵及收敛测试](tests/test_solver.R)，再指定一个尚不存在的输出目录。

```sh
Rscript --vanilla code/exp14-fd-refinement/tests/test_solver.R
Rscript --vanilla code/exp14-fd-refinement/run.R rerun tmp/fd14
```

入口在临时副本中运行[联合加密与误差分解](scripts/run_experiments.R)和[大步长检查](scripts/check_large_steps.R)，将新数据写入 `tmp/fd14/`，并用同一套程序核验。两项实验共用 [R 接口](R/solver.R)和[单线程 C++ 求解器](src/solver.cpp)。直接运行原脚本会更新模块内的归档，复测时请使用上面的入口。

论文采用 [Apple M3 上的原始记录](results/environment.txt)。每组配置预热后按种子 2026 交错计时。每次求解计入工作区分配、必要的三对角分解和全部时间步，编译及读写不计时。换机后耗时会变化。

## 可选绘图

[原始绘图程序](scripts/plot_results.py)使用 Python 3、Matplotlib、宋体和 Times New Roman。以下命令用重跑数据绘图，保留[原图](results/figures/grid_comparison.png)。新图保存在 `tmp/fd14-plot/results/figures/grid_comparison.png`。

```sh
mkdir -p tmp/fd14-plot/scripts tmp/fd14-plot/results
cp code/exp14-fd-refinement/scripts/plot_results.py tmp/fd14-plot/scripts/
cp tmp/fd14/grid_summary.csv tmp/fd14-plot/results/
python3 tmp/fd14-plot/scripts/plot_results.py
```
