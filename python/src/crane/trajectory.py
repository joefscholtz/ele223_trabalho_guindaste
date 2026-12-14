"""Trajetoria repouso-a-repouso sobre os waypoints, e feedforward."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import Plant
from .profiles import PROFILES, evaluate, peak_constants


def durations(way: np.ndarray, p: Plant, tc: dict,
              f_max: np.ndarray | None = None) -> np.ndarray:
    """T de cada trecho: o mesmo para os tres perfis (usa o mais exigente).

    Regras cinematicas (v, a, periodos pendulares) e, com f_max, a de esforco:
    T cresce ate max|u_ff| (grau 7) <= limits.force_fraction * f_max no trecho.
    """
    beta = tc["trapezoid_beta"]
    cv, ca = np.max([peak_constants(k, beta) for k in PROFILES], axis=0)
    lim, tim = tc["limits"], tc["timing"]
    a_xy = p.g * np.radians(lim["theta_ref_max_deg"])
    T = []
    for a, b in zip(way[:-1], way[1:]):
        d = np.abs(b - a)
        dxy, dl = d[:2].max(), d[2]
        if dxy > 1e-9:
            w0 = np.sqrt(p.g * (p.Mx + p.m) / (p.Mx * a[2]))
            t = max(cv * dxy / lim["v_xy"], np.sqrt(ca * dxy / a_xy),
                    tim["pendulum_periods"] * 2 * np.pi / w0)
        else:
            t = max(cv * dl / lim["v_l"], np.sqrt(ca * dl / lim["a_l"]),
                    tim["t_min_l"])
        t = np.ceil(t * 10) / 10
        if f_max is not None:
            cap = lim["force_fraction"] * np.asarray(f_max)
            seg = lambda T_: Trajectory(np.array([a, b]), np.array([T_]), "poly7", beta)
            while np.any(ff_peak(seg(t), p, 600) > cap):
                t = round(t + 0.1, 1)
        T.append(t)
    return np.array(T)


def ff_peak(traj, p: Plant, n: int = 3000) -> np.ndarray:
    """max |u_ff| por eixo ao longo da trajetoria."""
    return np.abs([feedforward(traj(ti), p)[0] for ti in np.linspace(0, traj.total, n)]).max(0)


@dataclass
class Trajectory:
    """Perfil aplicado a uma sequencia de waypoints (x, y, l)."""

    way: np.ndarray
    T: np.ndarray
    kind: str
    beta: float = 1 / 3

    @property
    def total(self) -> float:
        return float(self.T.sum())

    def __call__(self, t: float) -> np.ndarray:
        """Array (5, 3): posicao e derivadas 1..4 de (x, y, l)."""
        out = np.zeros((5, 3))
        if t >= self.total:
            out[0] = self.way[-1]
            return out
        starts = np.concatenate([[0.0], np.cumsum(self.T)])
        k = max(int(np.searchsorted(starts, t, side="right")) - 1, 0)
        T = self.T[k]
        s = evaluate(self.kind, np.array([(t - starts[k]) / T]), self.beta)[:, 0]
        delta = self.way[k + 1] - self.way[k]
        out[0] = self.way[k] + s[0] * delta
        for n in range(1, 5):
            out[n] = s[n] / T**n * delta
        return out

    def sample(self, t: np.ndarray) -> np.ndarray:
        return np.array([self(ti) for ti in t])


def feedforward(r: np.ndarray, p: Plant):
    """Inversao por planicidade: r = traj(t) com (x, y) = posicao da carga.

    theta = -pdd/g,  x = p + l pdd/g   (l constante no trecho (x,y))
    Retorna (u_ff[3], estado de referencia [qd(5), q(5)]).
    """
    g = p.g
    l, ld, ldd = r[0, 2], r[1, 2], r[2, 2]
    u = np.zeros(3)
    ref = np.zeros(10)
    for i, (M, D) in enumerate(((p.Mx, p.Dx), (p.My, p.Dy))):
        pos, v, a, j, sn = r[:, i]
        u[i] = (M + p.m) * a + D * v + l / g * (M * sn + D * j)
        ref[i] = v + l / g * j            # xd
        ref[3 + i] = -j / g               # thd
        ref[5 + i] = pos + l / g * a      # x
        ref[8 + i] = -a / g               # th
    u[2] = (p.Ml + p.m) * ldd + p.Dl * ld - p.m * g
    ref[2], ref[7] = ld, l
    return u, ref
