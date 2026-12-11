# 路径数与抽样误差

对应幻灯片第 13 页。固定查询点 $x=1/8$、终止时间 $T=0.5$ 和吸收边界，取 $a=0.2$、$D=0.05$、$f_0(x)=e^{-2x}\sin(\pi x)$。对 $(N,n)=(8,8),(16,32)$ 两个网格，分别取 $M=256,1024,4096,16384$ 条路径，每个配置独立重复 30 批。正式记录使用两个 OpenMP 线程。[幻灯片](../../presentation/slides.pdf#page=13) · [原图](figure.png)

对每个配置计算 $\sqrt{\sum_{r=1}^{30}(\hat u_r-u_{\rm ref})^2/30}$。`RMSE_discrete` 用同网格离散期望衡量抽样误差，`RMSE_true` 用连续解析解衡量总误差。对 $N=8$，随 $M$ 从 256 增至 16,384，前者由 0.011684 降至 0.001204。后者在最大路径数处为 0.002666，接近网格固有偏差 0.002386。图中同时给出理论标准误 $\sqrt{\operatorname{Var}(Y)/M}$ 和网格绝对偏差。[完整原始记录](../../data/original/openmp-final-20261117/raw/predictions.csv) · [原始汇总](../../data/original/openmp-final-20261117/summary/mc.csv)

在包含 `code/` 的目录执行以下命令。第一条仅用基础 R，从 `E1_E2` 的 240 条相关记录重算汇总。第二条编译原有 Rcpp/C++17 游走内核，按原始种子 20261116、每批 16 个逻辑块的随机流重新模拟。需要 Rcpp 及支持 OpenMP 的 C++17 编译环境。[原实验](../original/scripts/02_run.R) · [本地游走内核](../shared/src/random_walk.cpp)

本地归档保留了原表中本实验所需的行和列。逐批记录选自 `experiment=E1_E2`、`phase=accuracy`、`x=0.125` 的样本，再按本节参数选取配置。[逐批估计](archive/batches.csv) · [核验参考表](archive/reference.csv)

默认的 `archive` 只在终端打印结果。两种模式均可在命令末尾追加尚不存在的目录以导出文件。`rerun` 省略目录时写入本实验的 `output/年月日-时分秒/`。

```sh
Rscript code/02-walk-samples/run.R archive
Rscript code/02-walk-samples/run.R rerun
```

`batches.csv` 保存逐批估计及参照，`summary.csv` 给出八组指标，`mc_error.pdf` 以两幅双对数图重绘幻灯片中的四条曲线。脚本逐组核对两类 RMSE、离散偏差和重复次数。
