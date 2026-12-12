"""Shared coefficients, initial data and independently sampled evaluation points."""

import math

import numpy as np
import torch


T = 0.5
PEAK_X = math.atan(math.pi / 2) / math.pi
A = math.exp(-2 * PEAK_X) * math.sin(math.pi * PEAK_X)
DECAY = 0.05 * math.pi**2 + 0.2


def g(x):
    return torch.exp(-2 * x) * torch.sin(torch.pi * x)


def initial(x):
    return A * (g(x) / A).prod(dim=-1)


def test_set(d):
    x = np.random.default_rng(102026).uniform(size=(4096, d))
    # NumPy reference is evaluated independently of either PyTorch solver.
    factors = np.exp(-2 * x) * np.sin(np.pi * x) / A
    reference = A * np.prod(factors, axis=1) * np.exp(-DECAY * T)
    return x, reference
