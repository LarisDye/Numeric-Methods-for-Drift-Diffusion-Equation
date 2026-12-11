# PINN 的非负性和未见峰位置测试

沿用项目的一维漂移扩散方程、两端零边界及终态 T = 0.5。对四种初值分别重训，检验非负输出；对固定宽度的单峰族共同训练，再用冻结的权重预测未见的峰位置。原模型及参考解分别保存在同级 [跨初值实验目录](../initial_function_comparison/README.md)，基础训练程序见 [方法四](../method_4_pinn/README.md)。

| 报告中的比较 | 代码与存档结果 |
| --- | --- |
| 旧模型直接截零，对比同一预测前后的 RMSE | [检查程序](projection/check_projection.py) · [各时刻汇总](projection/results/summary.csv) |
| 各初值分别训练，原硬约束与非负结构配对 | [训练与评分](nonnegative/positivity_trial.py) · [时刻误差与负值数](nonnegative/grouped_snapshots.csv) · [独立网格与残差](nonnegative/grouped_checks.csv) |
| 同一网络预测新的峰位置 | [条件训练](conditional/test_centers.py) · [独立评分](conditional/evaluate_centers.py) · [逐位置和种子数据](conditional/results/heldout_by_seed.csv) · [误差中位数](conditional/results/heldout_summary.csv) |

非负网络把初值的衰减项与含 softplus 的非负修正项相加，适用于本实验中质量为正、端点为零的非负初值。在 t = 1/32、1/8、1/2 对 63 个内部点评价，低于 −10⁻⁸ 计为负值；每种初值另在 255 个空间内点和 40 个正时刻检验。保存的两批记录分为 nonnegative/positive（中央窄峰、紧支撑峰）和 nonnegative/positive_other（基准、近边界峰），均使用相同训练方案，目录中含预测、配对指标、运行时间和训练权重。

条件网络的输入为位置、时间和峰位置参数 c。宽度固定为 0.08，在 c = 0.20、0.35、0.50、0.65、0.80 联合训练，在另外四个范围内位置及两个范围外位置评分。比较普通条件网络、只用预设峰形、预设峰形加训练修正。冻结权重后以独立参考解计算每个位置、种子的空间 RMSE，再除以同一参考解的均方根。两种网络的范围内、范围外各有 12、6 个位置和种子组合，纯峰形各有 4、2 个位置。独立参考核对见 [正弦级数与镜像热核](conditional/results/reference_checks.csv)。

## 复现

从本 README 所在目录运行。Python 3.12、NumPy、SciPy 和 PyTorch 用于训练与评分，Matplotlib 用于绘图。原实验在 Apple M3、16 GB 内存、CPU 单线程及双精度下进行。种子为 7、17、27，固定配点共 1,024 个，优化预算为 2,000 步 Adam 和最多 400 次 L-BFGS。四种初值的 12 次非负训练累计约 122 秒，两种条件结构的 6 次训练累计约 68 秒，为各次训练记录之和，独立评价、文件读写和绘图另计。

读取已存实验结果可直接重绘 [报告插图](figures/pinn_results.png)。

```sh
python -B scripts/plot_report_results.py
```

从原始模型与数据复算截零结果，或重新训练并评分，使用单独的 reproduce 目录保存新记录。

```sh
python -B projection/check_projection.py --out reproduce/projection
python -B nonnegative/positivity_trial.py --project ../initial_function_comparison --output reproduce/nonnegative/positive --variant positive
python -B nonnegative/summarize.py reproduce/nonnegative
python -B conditional/test_centers.py --out reproduce/conditional
python -B conditional/evaluate_centers.py reproduce/conditional
```

要快速检查已存的非负网络，可直接查询某个时空点。要只重评条件网络，复制六个 .pt 权重至新的评分目录，再运行独立评分脚本。

```sh
python -B nonnegative/predict_checkpoint.py --project ../initial_function_comparison nonnegative/positive/center-7-positive.pt 0.17 0.03125
mkdir -p reproduce/conditional_saved
cp conditional/results/*.pt reproduce/conditional_saved/
python -B conditional/evaluate_centers.py reproduce/conditional_saved
```

Codex 辅助实现训练和评分程序、整理数据与绘图。核验使用原项目保存的旧网络配对、新权重重载、独立参考解比对和逐点误差重算。
