# 中文报告的引用材料

[正式论文](report.pdf) · [实验与复现](code/README.md) · [中文草稿](report-draft.md)

| 要查找的内容 | 入口 |
| --- | --- |
| 一维随机游走与卷积的七项数值实验 | [实验索引、参数和运行命令](code/README.md) |
| 第 6 节固定误差上限的对照实验 | [一维六种方法](code/08-terminal-benchmark/README.md) · [一至六维的时间与内存](code/09-dimension-budget/README.md) · [草稿补充的十二维内存下界与 PINN 实测](code/10-coupled-memory/README.md) |
| 显式 Euler 与 PINN 的高维对照 | [实验报告](code/high-dimension/REPORT.md) · [复现说明](code/high-dimension/README.md) · [正式结果](code/high-dimension/results/formal/summary.csv) |
| 误差、计算量和内存推导 | [误差推导](theory/01-accuracy.md) · [计算与存储开销](theory/02-computational-cost.md) |
| 图和演示材料 | [正文示意图](figures/) · [团队展示](slides.pdf) · [游走与卷积分稿](presentation/slides.pdf) · [反向随机游走动画](presentation/backward_walk_animation.gif) |
| 一维实验的数据来源 | [原始批次记录](data/original/) · [差分与 PINN 的对照数据](data/baselines/) |
| 参考文献 | [Black–Scholes 论文](references/black-scholes-1973.pdf) · [CMU 概率论讲义](references/cmu-advanced-probability-lecture-20.pdf) · [香港中文大学讲义题录](references/cuhk-mmat5030-lecture-8.md) |

运行草稿附录中的命令时，以本文件所在的 `report/` 为工作目录。每个一维实验的 `archive/` 目录保存了该实验核对数值所需的数据。

Black–Scholes 论文的本地副本来自普林斯顿大学课程网站。香港中文大学第 8 讲的原 PDF 链接返回 404，题录中保留了课程页和原始地址。[普林斯顿课程存档](https://www.cs.princeton.edu/courses/archive/fall08/cos323/papers/black_scholes73.pdf)
