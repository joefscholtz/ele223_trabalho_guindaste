"""Integracao RK4 de passo fixo."""
from __future__ import annotations

from typing import Callable

import numpy as np


def rk4(fun: Callable[[float, np.ndarray], np.ndarray], s0: np.ndarray,
        t: np.ndarray) -> np.ndarray:
    S = np.empty((len(t), len(s0)))
    S[0] = s0
    for k in range(len(t) - 1):
        h, tk, s = t[k + 1] - t[k], t[k], S[k]
        k1 = fun(tk, s)
        k2 = fun(tk + h / 2, s + h / 2 * k1)
        k3 = fun(tk + h / 2, s + h / 2 * k2)
        k4 = fun(tk + h, s + h * k3)
        S[k + 1] = s + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return S


def time_grid(horizon: float, dt: float) -> np.ndarray:
    return np.linspace(0.0, horizon, int(round(horizon / dt)) + 1)
