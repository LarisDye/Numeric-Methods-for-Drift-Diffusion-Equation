"""Twelve-dimensional PINN with a coupled initial condition, in float64."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import sys
import time

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import torch
from torch import nn

DIM = 12
T = 0.5
DIFFUSION = 0.05
DRIFT = 0.2
BETA = DRIFT / (2 * DIFFUSION)
DECAY = DIFFUSION * math.pi**2 + DRIFT**2 / (4 * DIFFUSION)
PEAK_X = math.atan(math.pi / BETA) / math.pi
A = math.exp(-BETA * PEAK_X) * math.sin(math.pi * PEAK_X)
PAIRS = math.comb(DIM, 2)
SEEDS = (7, 17, 27)


def envelope(x):
    factors = torch.exp(-BETA * x) * torch.sin(torch.pi * x) / A
    return A * factors.prod(dim=1)


def interaction(z):
    return (z.sum(dim=1).square() - z.square().sum(dim=1)) / (2 * PAIRS)


def make_network():
    model = nn.Sequential(nn.Linear(DIM + 2, 32), nn.Tanh(), nn.Linear(32, 32),
                          nn.Tanh(), nn.Linear(32, 1)).double()
    for layer in model:
        if isinstance(layer, nn.Linear):
            nn.init.xavier_normal_(layer.weight)
            nn.init.zeros_(layer.bias)
    return model


def scaled_solution(model, coordinates):
    z, s = coordinates[:, :DIM], coordinates[:, -1]
    initial = 1 + 8 * interaction(z)
    # Include the known initial profile as a feature, without any terminal data.
    features = torch.cat((coordinates, initial[:, None]), dim=1)
    return initial + s * model(features).squeeze(1)


def residual(model, points):
    # u = B(x) w(cos(pi*x), t/T). Applying the product and chain rules
    # removes the small common factor B from the residual in the interior.
    coords = points.detach().requires_grad_(True)
    w = scaled_solution(model, coords)
    grad = torch.autograd.grad(w.sum(), coords, create_graph=True)[0]
    z = coords[:, :DIM]
    operator = -3 * (z * grad[:, :DIM]).sum(dim=1)
    for j in range(DIM):
        diagonal = torch.autograd.grad(grad[:, j].sum(), coords, create_graph=True)[0][:, j]
        operator = operator + (1 - z[:, j].square()) * diagonal
    return grad[:, -1] / T + DECAY * w - DIFFUSION * math.pi**2 / DIM * operator


def collocation(device):
    generator = torch.Generator().manual_seed(2026)
    points = torch.rand((1024, DIM + 1), dtype=torch.float64, generator=generator)
    points[:, :DIM] = torch.cos(math.pi * points[:, :DIM])
    return points.to(device)


@torch.no_grad()
def predict(model, x):
    z = torch.cos(torch.pi * x)
    coords = torch.cat((z, torch.ones_like(z[:, :1])), dim=1)
    return envelope(x) * scaled_solution(model, coords)


def synchronize(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return time.perf_counter()


def fit(seed, device, queries, adam_steps, refinement):
    torch.manual_seed(seed)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    begin = synchronize(device)
    model = make_network().to(device)
    points = collocation(device)
    adam = torch.optim.Adam(model.parameters(), lr=0.003)
    for _ in range(adam_steps):
        adam.zero_grad(set_to_none=True)
        loss = residual(model, points).square().mean()
        loss.backward()
        adam.step()
    del adam, loss
    optimizer = torch.optim.LBFGS(model.parameters(), lr=1, max_iter=refinement,
                                  max_eval=2 * refinement, history_size=50,
                                  tolerance_grad=1e-12, tolerance_change=1e-15,
                                  line_search_fn="strong_wolfe")

    def closure():
        optimizer.zero_grad(set_to_none=True)
        loss = residual(model, points).square().mean()
        loss.backward()
        return loss

    optimizer.step(closure)
    trained = synchronize(device)
    values = predict(model, queries)
    end = synchronize(device)
    if device.type == "cuda":
        peak = torch.cuda.max_memory_allocated(device)
    else:
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform.startswith("linux"):
            peak *= 1024
    if not torch.isfinite(values).all():
        raise FloatingPointError("Non-finite predictions")
    state = optimizer.state[next(model.parameters())]
    metrics = dict(seed=seed, adam_steps=adam_steps, lbfgs_limit=refinement,
                   lbfgs_iterations=state["n_iter"], lbfgs_evaluations=state["func_evals"],
                   train_and_setup_seconds=trained-begin, query_seconds=end-trained,
                   total_seconds=end-begin, peak_bytes=peak)
    return metrics, values.cpu().numpy()


def make_test():
    rng = np.random.default_rng(102026)
    backgrounds = rng.uniform(size=(128, DIM - 1))
    first = np.tile((np.arange(32) + 0.5) / 32, len(backgrounds))
    base = np.column_stack((first, np.repeat(backgrounds, 32, axis=0)))
    lines = [np.roll(base, j, axis=1) for j in range(DIM)]
    random_points = np.random.default_rng(202612).uniform(size=(4096, DIM))
    return backgrounds, random_points, np.vstack([*lines, random_points])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--device", choices=("cuda", "cpu"), required=True)
    parser.add_argument("--seed", choices=SEEDS, type=int, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    device = torch.device(args.device)
    folder = args.out
    folder.mkdir(parents=True, exist_ok=True)
    machine = torch.cuda.get_device_name(device) if device.type == "cuda" else platform.machine()
    info = dict(device=args.device, machine=machine, torch=torch.__version__, numpy=np.__version__,
                python=platform.python_version(), cuda=torch.version.cuda,
                memory_kind="cuda_allocated" if device.type == "cuda" else "peak_rss",
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    env = folder / "environment.json"
    if env.exists():
        if json.loads(env.read_text()) != info:
            raise ValueError("Use a fresh directory for a different source or environment")
    else:
        env.write_text(json.dumps(info, indent=2) + "\n")
    record = folder / f"seed{args.seed}.json"
    if record.exists():
        raise FileExistsError("This seed is already complete")
    backgrounds, random_points, points = make_test()
    test = folder / "test.npz"
    if test.exists():
        with np.load(test, allow_pickle=False) as saved:
            np.testing.assert_array_equal(saved["backgrounds"], backgrounds)
            np.testing.assert_array_equal(saved["random_points"], random_points)
    else:
        np.savez_compressed(test, backgrounds=backgrounds, random_points=random_points)
    queries = torch.from_numpy(points).to(device)
    metrics, predictions = fit(args.seed, device, queries, 800, 160)
    np.savez_compressed(record.with_suffix(".npz"), prediction=predictions)
    record.write_text(json.dumps(metrics, indent=2) + "\n")
    print(metrics, flush=True)


if __name__ == "__main__":
    main()
