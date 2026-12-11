# 网格加密与总误差

对应幻灯片第 14 页。设 $a=0.2$、$D=0.05$、$T=0.5$、$f_0(x)=e^{-2x}\sin(\pi x)$，两端吸收。在 $x=1/8$ 比较三个网格，固定 $M=4096$，每个网格独立重复 30 批，使用两个 OpenMP 线程。取 $h=1/N$、$\tau=T/n$，保持 $D\tau/h^2=0.2$。[幻灯片](../../presentation/slides.pdf#page=14) · [原图](figure.png)

| $(N,n)$ | 离散期望相对连续解的绝对偏差 | 路径均值相对连续解的总 RMSE |
| --- | ---: | ---: |
| (8, 8) | 0.00238574 | 0.00376542 |
| (16, 32) | 0.00057466 | 0.00270567 |
| (32, 128) | 0.00014234 | 0.00322176 |

空间步长每减半，离散偏差约缩小四倍。三个网格上单批估计的理论标准误都约为 0.00305，已超过相应的离散偏差。因而有限批次测到的总 RMSE 可在加密后回升。[完整原始记录](../../data/original/openmp-final-20261117/raw/predictions.csv) · [原始汇总](../../data/original/openmp-final-20261117/summary/mc.csv)

在包含 `code/` 的目录执行以下命令。第一条仅用基础 R，从随附的 90 条逐批记录重算汇总。第二条需要 Rcpp 和支持 OpenMP 的 C++17 编译环境。它从种子 20261116 重建原实验的随机流分配，只对本实验的三个配置模拟路径。其中两个较粗网格与路径数实验共享同一批次。[原实验](../original/scripts/02_run.R) · [本地游走内核](../shared/src/random_walk.cpp)

本地归档保留了原表中本实验所需的行和列。逐批记录选自 `experiment=E1_E2`、`phase=accuracy`、`x=0.125` 的样本，再按本节参数选取配置。[逐批估计](archive/batches.csv) · [核验参考表](archive/reference.csv)

默认的 `archive` 只在终端打印结果。两种模式均可在命令末尾追加尚不存在的目录以导出文件。`rerun` 省略目录时写入本实验的 `output/年月日-时分秒/`。

```sh
Rscript code/03-walk-grid/run.R archive
Rscript code/03-walk-grid/run.R rerun
```

`batches.csv` 包含各批次估计与参照，`summary.csv` 包含三个网格的偏差、RMSE 和理论标准误，`mc_grid.pdf` 重绘离散偏差和总 RMSE 随 $h$ 的变化。脚本将汇总与原记录逐项核对。
