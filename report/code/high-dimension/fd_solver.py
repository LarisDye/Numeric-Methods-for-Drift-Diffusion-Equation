"""Full-grid explicit Euler and multilinear queries for the dimension experiment."""

import math
import statistics
import time

import torch

from problem import A, T, g


def _sync(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)


def _solve_grid(d, N, device, *, warmup=False):
    n_steps = math.ceil(0.05 * T * N**2 / 0.4)
    dt = T / n_steps
    diffusion = 0.05 * dt * N**2 / d
    drift = 0.2 * dt * N / (2 * d)
    center_weight = 1 - 2 * d * diffusion

    # Form the product initial condition without allocating d coordinate grids.
    axis = torch.linspace(0.0, 1.0, N + 1, dtype=torch.float64, device=device)
    factor = g(axis) / A
    factor[0] = factor[-1] = 0.0
    old = A * factor
    for _ in range(1, d):
        old = old.unsqueeze(-1) * factor
    new = torch.zeros_like(old)

    interior = (slice(1, -1),) * d
    neighbors = []
    for axis_index in range(d):
        left = list(interior)
        right = list(interior)
        left[axis_index] = slice(0, -2)
        right[axis_index] = slice(2, None)
        neighbors.append((tuple(left), tuple(right)))

    for _ in range(1 if warmup else n_steps):
        # Both buffers have zero faces. Only the interior gets overwritten.
        output = new[interior]
        torch.mul(old[interior], center_weight, out=output)
        for left, right in neighbors:
            output.add_(old[left], alpha=diffusion - drift)
            output.add_(old[right], alpha=diffusion + drift)
        old, new = new, old
    return old, n_steps


def _interpolate(grid, points):
    """Gather the corners of each cell, then interpolate one axis at a time."""
    N = grid.size(0) - 1
    scaled = points * N
    lower = scaled.floor().to(torch.long).clamp_(0, N - 1)
    fractions = scaled - lower
    strides = grid.stride()
    origins = torch.zeros(len(points), dtype=torch.long, device=points.device)
    offsets = torch.zeros(1, dtype=torch.long, device=points.device)
    for axis, stride in enumerate(strides):
        origins.add_(lower[:, axis], alpha=stride)
        offsets = torch.stack((offsets, offsets + stride), dim=1).reshape(-1)
    values = grid.view(-1)[origins[:, None] + offsets]
    for axis in reversed(range(points.shape[1])):
        values = torch.lerp(values[:, ::2], values[:, 1::2], fractions[:, axis:axis + 1])
    return values[:, 0]


@torch.no_grad()
def run_fd(d, N, points, device, repeats=5):
    """Return timing/peak-allocation records and the terminal query predictions."""
    device = torch.device(device)
    if d < 1 or N < 2 or repeats < 1 or points.ndim != 2 or points.shape[1] != d:
        raise ValueError("Expected d >= 1, N >= 2, repeats >= 1 and (query count, d) points")
    if (points.device.type != device.type or
            (device.index is not None and points.device.index != device.index) or
            points.dtype != torch.float64):
        raise ValueError("Query points must already be float64 on the requested device")
    if not bool(((points >= 0) & (points <= 1)).all()):
        raise ValueError("Queries must lie in the closed unit box")

    warm_grid, _ = _solve_grid(d, N, device, warmup=True)
    _interpolate(warm_grid, points)
    _sync(device)
    del warm_grid

    totals, queries, solves, peaks = [], [], [], []
    for rep in range(repeats):
        if device.type == "cuda":
            torch.cuda.reset_peak_memory_stats(device)
        _sync(device)
        started = time.perf_counter()
        grid, n_steps = _solve_grid(d, N, device)
        _sync(device)
        solved = time.perf_counter()
        predicted = _interpolate(grid, points)
        _sync(device)
        ended = time.perf_counter()
        totals.append(ended - started)
        solves.append(solved - started)
        queries.append(ended - solved)
        if device.type == "cuda":
            peaks.append(torch.cuda.max_memory_allocated(device))
        if rep == repeats - 1:
            prediction = predicted.cpu().numpy()
        del grid, predicted

    row = {
        "total_seconds": statistics.median(totals),
        "solve_seconds": statistics.median(solves),
        "query_seconds": statistics.median(queries),
        "peak_bytes": max(peaks, default=None),
        "n_steps": n_steps,
        "nodes": (N + 1)**d,
        "repeats": repeats,
        "total_seconds_repeats": totals,
        "solve_seconds_repeats": solves,
        "query_seconds_repeats": queries,
        "peak_bytes_repeats": peaks,
    }
    return row, prediction
