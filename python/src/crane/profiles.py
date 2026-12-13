"""Perfis s(tau), tau em [0,1], e derivadas em relacao a tau (ordens 0..4)."""
from __future__ import annotations

import numpy as np
from numpy.polynomial import Polynomial

POLYS = {
    "quintic": Polynomial([0, 0, 0, 10, -15, 6]),
    "poly7": Polynomial([0, 0, 0, 0, 35, -84, 70, -20]),
}
PROFILES = ("trapezoid", "quintic", "poly7")


def evaluate(kind: str, tau: np.ndarray, beta: float = 1 / 3) -> np.ndarray:
    """Retorna array (5, N): s, s', s'', s''', s''''.

    No trapezio as derivadas 3 e 4 sao impulsos e ficam zeradas.
    """
    tau = np.clip(np.asarray(tau, dtype=float), 0.0, 1.0)
    out = np.zeros((5, tau.size))
    if kind == "trapezoid":
        v = 1.0 / (1.0 - beta)
        a = v / beta
        up, down = tau < beta, tau > 1.0 - beta
        mid = ~(up | down)
        out[0] = np.select([up, mid, down], [
            0.5 * a * tau**2, v * (tau - beta / 2), 1 - 0.5 * a * (1 - tau) ** 2])
        out[1] = np.select([up, mid, down], [a * tau, v + 0 * tau, a * (1 - tau)])
        out[2] = np.select([up, mid, down], [a + 0 * tau, 0 * tau, -a + 0 * tau])
        out[2][(tau == 0.0) | (tau == 1.0)] = 0.0
        return out
    P = POLYS[kind]
    for k in range(5):
        out[k] = (P.deriv(k) if k else P)(tau)
    return out


def peak_constants(kind: str, beta: float = 1 / 3) -> tuple[float, float]:
    """(max |s'|, max |s''|): v_max = cv*D/T, a_max = ca*D/T^2."""
    s = evaluate(kind, np.linspace(1e-9, 1 - 1e-9, 20001), beta)
    return float(np.abs(s[1]).max()), float(np.abs(s[2]).max())
