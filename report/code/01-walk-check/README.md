# 反向随机游走的小网格检验

对应幻灯片第 12 页。在区间 $[0,1]$ 上取 $a=0.2$、$D=0.05$、$T=0.5$，初值为 $f_0(x)=e^{-2x}\sin(\pi x)$，两个端点的边界值均为零。空间分成 $N=8$ 段，回溯 $n=8$ 步，从 $x=1/8$ 出发。[幻灯片](../../presentation/slides.pdf#page=12)

每条路径记一个样本值 $Y$。回溯中一旦碰到端点，就记 $Y=0$ 并停止。若走完 $n$ 步都未触边，就记初始时刻终点处的函数值 $Y=f_0(x_j)$，其中 $x_j$ 是该路径最后所在的节点。求平均时，分母取模拟的总路径数。

1. 固定同一条 L’Ecuyer-CMRG 随机流，让 R 与串行 Rcpp 各计算 256 条路径，逐项比较总路径数（`M`）、样本值之和（`sum_y`）、样本值的平方和（`sum_y2`）、未触边路径数（`alive`）和所有路径实际走过的总步数（`sum_steps`），要求最大绝对差小于 $10^{-12}$。
2. 独立模拟 10 批，每批 4,096 条路径，使用一个线程。在内部节点上，转移矩阵 $Q$ 给出 $u_{\rm disc}=Q^nf_0$ 与 $E[Y^2]=Q^n(f_0^2)$。在查询点用 $\sqrt{\operatorname{Var}(Y)/(10\times4096)}$ 标准化十批均值相对 $u_{\rm disc}$ 的绝对偏差。历史记录为 $z=0.0502879$，通过 $z<4$ 的检验。[原测试](../original/scripts/01_tests.R) · [原始检查记录](../../data/original/tests/e0_tests.csv)

在包含 `code/` 的目录执行以下命令。第一条用基础 R 读取本实验随附的两项原始检查记录。第二条从种子 20261116 重新抽样，需要 R、Rcpp 和支持 OpenMP 的 C++17 编译环境。[本地检查记录](archive/checks.csv)

默认的 `archive` 只在终端打印结果。两种模式均可在命令末尾追加尚不存在的目录以导出文件。`rerun` 省略目录时写入本实验的 `output/年月日-时分秒/`。

```sh
Rscript code/01-walk-check/run.R archive
Rscript code/01-walk-check/run.R rerun
```

导出文件包括 `checks.csv`。原档只保存了通过标记和舍入后的 $z$ 值。重新抽样还会输出实际的实现差值及 `batches.csv`，后者包含十个独立估计、离散期望和单条路径样本值的方差 $\operatorname{Var}(Y)$。[游走实现](../shared/src/random_walk.cpp) · [离散参照与求解入口](../shared/R/random_walk.R)
