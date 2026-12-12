# 实验 11　用同一网络预测未参加训练的峰位置

对应论文第 5.4 节。固定高斯峰宽度参数为 0.08，将峰位置 `c` 与空间坐标和时间一起输入 PINN。每个网络在 0.20、0.35、0.50、0.65、0.80 五个位置联合训练。测试时冻结权重，只改变输入中的峰位置。

## 核验归档

下列命令从 `report/` 目录运行。[入口程序](run.py)只用 Python 标准库读取 [7938 个逐点预测](results/heldout_points.csv)，不需要安装 PyTorch。

```sh
python3 code/exp11-pinn-centers/run.py archive
```

在每个峰位置、种子和时刻，先对 63 个内部节点计算空间 RMSE，再除以同批参考值的均方根。程序核对[逐种子误差](results/heldout_by_seed.csv)及[分组中位数](results/heldout_summary.csv)。训练范围内、外分别用 4、2 个测试位置，每种网络取 7、17、27 三个种子。预设峰形无需训练，每个位置只计一次。

| 测试峰位置 | 普通条件 PINN | 预设峰形加网络修正 | 只用预设峰形 |
|---|---:|---:|---:|
| 范围内 0.275、0.425、0.575、0.725 | 16.07% | 1.07% | 18.23% |
| 范围外 0.10、0.90 | 81.24% | 9.66% | 71.09% |

表中为终态 `t=0.5` 的相对 RMSE 中位数。文件中三列方法的标识依次为 `vanilla`、`guided`、`envelope`。归档还包含 `t=1/32`、`1/8` 的结果。

## 从头训练和独立评分

建议使用 Python 3.12。以下命令要求输出目录尚不存在，重跑时请另取目录名。

```sh
python3 -m pip install numpy==1.26.4 scipy==1.13.1 torch==2.10.0
python3 code/exp11-pinn-centers/run.py rerun tmp/pinn11
```

[训练程序](test_centers.py)以种子 2026 生成共 1024 个时空配点，轮流分配五个峰位置。每个网络先训练 2000 步 Adam，再用 L-BFGS 精修至多 400 次，采用 CPU 单线程和双精度。归档使用 PyTorch 2.10.0，详见[训练设置](results/settings.json)。

[评分程序](evaluate_centers.py)重新加载六个模型，以正弦级数计算参考值，并用镜像热核积分独立检查，要求最大绝对差小于 1e-11。[两种参考值的差异](results/reference_checks.csv)与模型、预测和误差表一起保存在输出目录中。若只想复用归档权重进行独立评分，可在新的目录中运行以下命令。

```sh
mkdir -p tmp
mkdir tmp/pinn11-saved && cp code/exp11-pinn-centers/results/*.pt tmp/pinn11-saved/ &&
  python3 -B code/exp11-pinn-centers/evaluate_centers.py tmp/pinn11-saved
```

训练、评分脚本与原始记录复制自顾正煊的 `zhengxuan_gu/pinn_feasibility/conditional/`。本目录可独立运行。两个原脚本未显式指定输出目录时会写入 `results/`，推荐通过上述入口重训以保留原始记录。
