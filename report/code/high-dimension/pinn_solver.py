"""双精度硬约束 PINN。训练只读取初值、边界和方程系数。"""

from statistics import median
from time import perf_counter

import torch
from torch import nn

from problem import T, initial


class HardPINN(nn.Module):
    """输入最后一列为物理时间，输出为每个坐标的一个标量。"""

    def __init__(self, d):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(d + 1, 32), nn.Tanh(), nn.Linear(32, 32), nn.Tanh(),
            nn.Linear(32, 1),
        ).double()
        # 和原来的一维实现一样，在 CPU 上以双精度初始化，再移到实验设备。
        for layer in self.net:
            if isinstance(layer, nn.Linear):
                nn.init.xavier_normal_(layer.weight)
                nn.init.zeros_(layer.bias)

    def forward(self, coordinates):
        x = coordinates[:, :-1]
        s = coordinates[:, -1:] / T
        raw = self.net(torch.cat((x, s), dim=1)).squeeze(-1)
        boundary_factor = (4 * x * (1 - x)).prod(dim=1)
        return initial(x) + s[:, 0] * boundary_factor * raw


def pde_residual(model, coordinates):
    """对完整预测求导。拉普拉斯算子只取各空间轴的二阶纯导数。"""
    z = coordinates.detach().requires_grad_(True)
    d = z.shape[1] - 1
    gradient = torch.autograd.grad(model(z).sum(), z, create_graph=True)[0]
    spatial = gradient[:, :d]
    laplacian = torch.zeros_like(gradient[:, -1])
    for axis in range(d):
        second = torch.autograd.grad(spatial[:, axis].sum(), z, create_graph=True)[0]
        laplacian = laplacian + second[:, axis]
    return gradient[:, -1] - (0.2 * spatial.sum(dim=1) + 0.05 * laplacian) / d


def training_points(d, device):
    rng = torch.Generator(device="cpu").manual_seed(2026)
    points = torch.rand(1024, d + 1, dtype=torch.float64, generator=rng)
    points = 1e-12 + (1 - 2e-12) * points
    points[:, -1] *= T
    return points.to(device)


def synchronized_time(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return perf_counter()


@torch.no_grad()
def query(model, points):
    times = points.new_full((points.shape[0], 1), T)
    return model(torch.cat((points, times), dim=1))


def run_pinn(d, seed, points, device, adam_steps=2000, lbfgs_iters=400):
    """返回两阶段各一行累计计时，以及相同顺序的终态预测 NumPy 数组。"""
    device = torch.device(device)
    if points.ndim != 2 or points.shape[1] != d or points.shape[0] == 0:
        raise ValueError("查询点应为非空的 n×d 张量")
    if d < 1 or adam_steps < 1 or lbfgs_iters < 1 or points.dtype != torch.float64:
        raise ValueError("维数、优化步数须为正，查询点须为 float64")
    if points.device.type != device.type or (
        device.index is not None and points.device.index != device.index
    ):
        raise ValueError("查询点与求解器须在同一设备上")
    device = points.device
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    start = synchronized_time(device)
    torch.manual_seed(seed)
    model = HardPINN(d).to(device)
    collocation = training_points(d, device)
    adam = torch.optim.Adam(model.parameters(), lr=0.001)
    setup_seconds = synchronized_time(device) - start
    adam_peak = torch.cuda.max_memory_allocated(device) if device.type == "cuda" else 0

    # 只预热求导、反向和前向。权重与优化器状态保持初始化值。
    pde_residual(model, collocation).square().mean().backward()
    adam.zero_grad(set_to_none=True)
    query(model, points)
    train_start = synchronized_time(device)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    for _ in range(adam_steps):
        adam.zero_grad(set_to_none=True)
        loss = pde_residual(model, collocation).square().mean()
        loss.backward()
        adam.step()
    train_seconds = synchronized_time(device) - train_start
    if not torch.isfinite(loss.detach()).item():
        raise FloatingPointError("Adam 阶段出现非有限损失")
    del loss
    rows, predictions = [], []

    def record(stage, iterations, closure_evaluations):
        start = synchronized_time(device)
        values = query(model, points)
        query_seconds = synchronized_time(device) - start
        peak = None
        if device.type == "cuda":
            peak = max(adam_peak, torch.cuda.max_memory_allocated(device))
        predictions.append(values.cpu().numpy())
        if not torch.isfinite(values).all().item():
            raise FloatingPointError(f"{stage} 阶段出现非有限预测")
        # 首次查询计入 total；额外查询只测已经训练好的网络。
        del values
        repeats = []
        for _ in range(5):
            start = synchronized_time(device)
            query(model, points)
            repeats.append(synchronized_time(device) - start)
        rows.append(dict(
            stage=stage, adam_steps=adam_steps, lbfgs_iterations=iterations,
            lbfgs_closure_evaluations=closure_evaluations,
            setup_seconds=setup_seconds, train_seconds=train_seconds,
            query_seconds=query_seconds, warm_query_seconds=median(repeats),
            total_seconds=setup_seconds + train_seconds + query_seconds,
            peak_bytes=peak,
        ))

    record("adam", 0, 0)
    if device.type == "cuda":
        adam_peak = rows[0]["peak_bytes"]
        torch.cuda.reset_peak_memory_stats(device)
    start = synchronized_time(device)
    del adam
    optimizer = torch.optim.LBFGS(
        model.parameters(), lr=1, max_iter=lbfgs_iters, max_eval=2 * lbfgs_iters,
        history_size=50, line_search_fn="strong_wolfe",
        tolerance_grad=1e-12, tolerance_change=1e-15,
    )
    setup_seconds += synchronized_time(device) - start

    def closure():
        optimizer.zero_grad(set_to_none=True)
        loss = pde_residual(model, collocation).square().mean()
        loss.backward()
        return loss

    start = synchronized_time(device)
    optimizer.step(closure)
    train_seconds += synchronized_time(device) - start
    state = optimizer.state[next(model.parameters())]
    record("lbfgs", state["n_iter"], state["func_evals"])
    return rows, predictions
