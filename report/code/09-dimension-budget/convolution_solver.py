"""Full-grid Gaussian convolution with zero faces and multilinear queries."""

import math
import statistics
import time

import torch

from fd_solver import _interpolate, _sync
from problem import A, T, g


def _axis_operator(d, N, cutoff, device):
    """Assemble the reflected, truncated quadrature matrix for a single axis."""
    drift = 0.2 / d
    diffusion = 0.05 / d
    beta = drift / (2 * diffusion)
    gamma = drift**2 / (4 * diffusion)
    sigma = math.sqrt(2 * diffusion * T)
    K = math.ceil(cutoff * sigma * N)
    offsets = torch.arange(-K, K + 1, device=device, dtype=torch.float64)
    weights = torch.exp(-0.5 * (offsets / (N * sigma))**2)
    weights /= math.sqrt(2 * math.pi) * N * sigma

    # Fold offsets modulo 2N. Column j contributes positively at j + 2mN
    # and negatively at -j + 2mN, even if the window spans several periods.
    period = 2 * N
    padding = (-weights.numel()) % period
    folded = torch.nn.functional.pad(weights, (0, padding)).view(-1, period).sum(0)
    j = torch.arange(N + 1, device=device)
    i = j[:, None]
    matrix = folded[(i - j + K) % period] - folded[(i + j + K) % period]
    # Undo the drift transform after acting on exp(beta*x) times the data.
    matrix *= torch.exp((j - i).double() * (beta / N) - gamma * T)
    matrix[0] = matrix[-1] = 0
    return matrix, K


def _solve_grid(d, N, device, cutoff):
    width = N + 1
    axis = torch.linspace(0, 1, width, device=device, dtype=torch.float64)
    factor = g(axis) / A
    factor[0] = factor[-1] = 0
    grid = A * factor
    for _ in range(1, d):
        grid = grid.unsqueeze(-1) * factor

    operator, K = _axis_operator(d, N, cutoff, device)
    scratch = torch.empty_like(grid)
    for _ in range(d):
        # Each product maps (x1, ..., xd) to (x2, ..., xd, x1). Writing the
        # rotated layout directly keeps both full grids contiguous. After d
        # applications the original axis order is restored.
        lines = grid.view(width, -1).T
        torch.mm(lines, operator.T, out=scratch.view(-1, width))
        grid, scratch = scratch, grid
    return grid, K


@torch.no_grad()
def run_convolution(d, N, points, device, repeats=5, cutoff=6):
    """Time initial sampling, all axis products, and one batch of queries."""
    device = torch.device(device)
    if d < 1 or N < 2 or repeats < 1 or points.ndim != 2 or points.shape[1] != d:
        raise ValueError("Expected d >= 1, N >= 2, repeats >= 1 and (query count, d) points")
    if not math.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Expected a finite positive kernel cutoff")
    if (points.device.type != device.type or
            (device.index is not None and points.device.index != device.index) or
            points.dtype != torch.float64):
        raise ValueError("Query points must already be float64 on the requested device")
    if not bool(((points >= 0) & (points <= 1)).all()):
        raise ValueError("Queries must lie in the closed unit box")

    warm_grid, _ = _solve_grid(d, N, device, cutoff)
    _interpolate(warm_grid, points)
    _sync(device)
    del warm_grid

    totals, queries, solves, peaks = [], [], [], []
    for rep in range(repeats):
        if device.type == "cuda":
            torch.cuda.reset_peak_memory_stats(device)
        _sync(device)
        started = time.perf_counter()
        grid, K = _solve_grid(d, N, device, cutoff)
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
        "N": N,
        "c": cutoff,
        "K": K,
        "nodes": (N + 1)**d,
        "repeats": repeats,
        "total_seconds": statistics.median(totals),
        "solve_seconds": statistics.median(solves),
        "query_seconds": statistics.median(queries),
        "peak_bytes": max(peaks, default=None),
        "total_seconds_repeats": totals,
        "solve_seconds_repeats": solves,
        "query_seconds_repeats": queries,
        "peak_bytes_repeats": peaks,
    }
    return row, prediction
