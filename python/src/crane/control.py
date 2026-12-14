"""Realimentacao de estados com integrador(es) e ganhos agendados em l.

Subsistemas: x, y -> [xd, thd, x, th];  l -> [ld, l]  (mesma ordem do artigo).
Estados do integrador: xa1' = e, xa2' = xa1, com e = r - y.
Lei:  u = -K x + ki . xa           (B, D)
      u = u_ff - K (x - x_ref) + ki . xa,  xa1' = x_ref - x   (C)
Poles: polo do atrito mantido, par pendular (zeta, w0(l)), e um polo
multiplo em -omega_p com n_int + 1 repeticoes (posicao + integradores).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import Plant
from .lti_models import axis_matrices
from .nl_model import dynamics, load_position
from .planner import clearance
from .simulate import rk4
from .trajectory import feedforward

IDS = {"x": [0, 3, 5, 8], "y": [1, 4, 6, 9], "l": [2, 7]}
POS = {"x": 2, "y": 2, "l": 1}      # indice da posicao no subsistema
AXES = "xyl"
DEG = 180 / np.pi


@dataclass(frozen=True)
class Spec:
    name: str
    n_int: int          # numero de integradores
    ff: bool            # feedforward + referencia de estados


SPECS = {"B": Spec("B", 1, False), "C": Spec("C", 1, True), "D": Spec("D", 2, False)}


# ---------------------------------------------------------------- projeto
def ackermann(A: np.ndarray, B: np.ndarray, poles) -> np.ndarray:
    """K tal que eig(A - B K) = poles (SISO; aceita polos repetidos)."""
    n = len(B)
    W = np.column_stack([np.linalg.matrix_power(A, k) @ B for k in range(n)])
    c = np.real(np.poly(poles))
    phi = sum(ci * np.linalg.matrix_power(A, n - i) for i, ci in enumerate(c))
    e = np.zeros(n)
    e[-1] = 1.0
    return e @ np.linalg.solve(W, phi)


def desired_poles(axis: str, p: Plant, l: float, zeta: float, wp: float, n_int: int):
    A, _, _ = axis_matrices(axis, p, l)
    lam = np.linalg.eigvals(A)
    friction = float(min(lam.real[np.abs(lam.imag) < 1e-9]))
    multiple = [-wp] * (n_int + 1)
    if axis == "l":
        return [friction] + multiple
    M = p.Mx if axis == "x" else p.My
    w0 = np.sqrt(p.g * (M + p.m) / (M * l))
    d = w0 * np.sqrt(1 - zeta**2)
    return [friction, -zeta * w0 + 1j * d, -zeta * w0 - 1j * d] + multiple


def augmented(axis: str, p: Plant, l: float, n_int: int):
    A, B, C = axis_matrices(axis, p, l)
    n = len(B)
    Aa = np.zeros((n + n_int, n + n_int))
    Aa[:n, :n] = A
    Aa[n, :n] = -C
    for i in range(1, n_int):
        Aa[n + i, n + i - 1] = 1.0
    Ba = np.zeros(n + n_int)
    Ba[:n] = B
    return Aa, Ba


def design(axis: str, p: Plant, l: float, zeta: float, wp: float, n_int: int):
    """(K, ki) com u = -K x + ki . xa."""
    Aa, Ba = augmented(axis, p, l, n_int)
    n = len(Ba) - n_int
    Ka = ackermann(Aa, Ba, desired_poles(axis, p, l, zeta, wp, n_int))
    return Ka[:n], -Ka[n:]


def lag_time(poles) -> float:
    """tau = -sum Re(1/p_i): erro de rampa do tipo 1 e e_ss = v tau."""
    return float(-np.sum((1.0 / np.asarray(poles, dtype=complex)).real))


class Gains:
    """K(l), ki(l) em grade; interpolacao linear no l medido."""

    def __init__(self, p: Plant, zeta: float, wp: float, n_int: int, points: int = 37):
        self.n_int = n_int
        self.grid = np.linspace(p.l_min, p.l_max, points)
        self.table = {
            a: np.array([np.concatenate(design(a, p, l, zeta, wp, n_int)) for l in self.grid])
            for a in "xy"}
        self.const_l = design("l", p, p.l0, zeta, wp, n_int)

    def __call__(self, axis: str, l: float):
        if axis == "l":
            return self.const_l
        g = self.grid
        i = int(np.clip(np.searchsorted(g, l) - 1, 0, len(g) - 2))
        w = float(np.clip((l - g[i]) / (g[i + 1] - g[i]), 0.0, 1.0))
        row = (1 - w) * self.table[axis][i] + w * self.table[axis][i + 1]
        return row[:4], row[4:]


# ------------------------------------------------------------ referencias
@dataclass
class Refs:
    """Referencias em dt/2 (indice k: t = k dt/2), para o RK4."""
    t: np.ndarray            # (N,) passo dt
    R: np.ndarray            # (2N-1, 5, 3) caminho e derivadas
    UFF: np.ndarray          # (2N-1, 3)
    REF: np.ndarray          # (2N-1, 10)

    @property
    def path(self) -> np.ndarray:
        return self.R[::2, 0, :]


def _grids(horizon: float, dt: float):
    n = int(np.ceil(horizon / dt - 1e-9))
    return np.arange(n + 1) * dt, np.arange(2 * n + 1) * (dt / 2)


def _refs_from(R: np.ndarray, t: np.ndarray, p: Plant) -> Refs:
    U, Rf = zip(*[feedforward(r, p) for r in R])
    return Refs(t, R, np.array(U), np.array(Rf))


def trajectory_refs(traj, p: Plant, dt: float, tail: float) -> Refs:
    t, t2 = _grids(traj.total + tail, dt)
    return _refs_from(np.array([traj(ti) for ti in t2]), t, p)


def hold_refs(point: np.ndarray, p: Plant, dt: float, horizon: float) -> Refs:
    t, t2 = _grids(horizon, dt)
    R = np.zeros((len(t2), 5, 3))
    R[:, 0, :] = point
    return _refs_from(R, t, p)


# ------------------------------------------------------------- simulacao
def initial_integrators(spec: Spec, gains: Gains, s0: np.ndarray) -> np.ndarray:
    """xa(0) que faz u(0) = 0 em equilibrio (so B e D; no C xa(0) = 0)."""
    xa = np.zeros((3, spec.n_int))
    if spec.ff:
        return xa
    for j, axis in enumerate(AXES):
        K, ki = gains(axis, s0[7])
        xa[j, -1] = K[POS[axis]] * s0[IDS[axis]][POS[axis]] / ki[-1]
    return xa


def control_law(spec: Spec, gains: Gains, p: Plant, refs: Refs, k: int,
                s: np.ndarray, xa: np.ndarray):
    """(f[3], dxa[3, n_int]) com realimentacao de estados completa."""
    f = np.zeros(3)
    dxa = np.zeros_like(xa)
    for j, axis in enumerate(AXES):
        xt = s[IDS[axis]]
        K, ki = gains(axis, s[7])
        i = POS[axis]
        if spec.ff:
            xr = refs.REF[k][IDS[axis]]
            f[j] = refs.UFF[k][j] - K @ (xt - xr) + ki @ xa[j]
            dxa[j, 0] = xr[i] - xt[i]
        else:
            f[j] = -K @ xt + ki @ xa[j]
            dxa[j, 0] = refs.R[k][0, j] - xt[i]
        if spec.n_int == 2:
            dxa[j, 1] = xa[j, 0]
    if not spec.ff:
        f[2] += -p.m * p.g            # compensacao da gravidade em l
    return f, dxa


def simulate(p: Plant, refs: Refs, s0: np.ndarray, *, spec: Spec | None = None,
             gains: Gains | None = None, mode: str = "closed") -> dict:
    """mode: 'closed' (realimentacao), 'ff' (feedforward puro) ou 'open' (u = 0)."""
    t = refs.t
    dt = t[1] - t[0]
    n_int = spec.n_int if spec else 1
    xa0 = initial_integrators(spec, gains, s0) if mode == "closed" else np.zeros((3, n_int))
    hold = np.array([0.0, 0.0, -p.m * p.g])
    F = np.zeros((len(t), 3))

    def fun(ti, z):
        k = int(round(ti / (dt / 2)))
        if mode == "closed":
            f, dxa = control_law(spec, gains, p, refs, k, z[:10], z[10:].reshape(3, n_int))
        else:
            f, dxa = (refs.UFF[k] if mode == "ff" else hold), np.zeros((3, n_int))
        if k % 2 == 0:
            F[k // 2] = f
        return np.concatenate([dynamics(z[:10], f, p), dxa.ravel()])

    Z = rk4(fun, np.concatenate([s0, xa0.ravel()]), t)
    return {"t": t, "S": Z[:, :10], "F": F, "path": refs.path}


def metrics(res: dict, sc: dict, settle: float) -> dict:
    """(metricas, erro (N,3) em m, posicao da carga (N,3)); graus e mm nas metricas."""
    t, S, path = res["t"], res["S"], res["path"]
    q = S[:, 5:10]
    pos = load_position(q)
    e = np.column_stack([pos[:, 0] - path[:, 0], pos[:, 1] - path[:, 1], q[:, 2] - path[:, 2]])
    after = t >= t[-1] - settle
    F = res["F"]
    return {
        "rmse_x": 1000 * np.sqrt(np.mean(e[:, 0] ** 2)),
        "rmse_y": 1000 * np.sqrt(np.mean(e[:, 1] ** 2)),
        "rmse_l": 1000 * np.sqrt(np.mean(e[:, 2] ** 2)),
        "max_x": 1000 * np.abs(e[:, 0]).max(),
        "max_y": 1000 * np.abs(e[:, 1]).max(),
        "max_l": 1000 * np.abs(e[:, 2]).max(),
        "max_thx": DEG * np.abs(q[:, 3]).max(),
        "max_thy": DEG * np.abs(q[:, 4]).max(),
        "residual": DEG * np.abs(q[after, 3:]).max(),
        "folga": 1000 * float(clearance(pos, sc, sc["load_radius"], sc["load_radius"]).min()),
        "fx": np.abs(F[:, 0]).max(), "fy": np.abs(F[:, 1]).max(), "fl": np.abs(F[:, 2]).max(),
    }, e, pos


def settling_time(t: np.ndarray, q: np.ndarray, limit_deg: float) -> float:
    """Ultimo instante em que max(|th_x|, |th_y|) supera limit_deg."""
    th = DEG * np.abs(q[:, 3:5]).max(axis=1)
    above = np.where(th > limit_deg)[0]
    return float(t[above[-1]]) if len(above) else 0.0


# ------------------------------------------------------- rampa (linear)
def ramp_error(spec: Spec, axis: str, p: Plant, l: float, zeta: float, wp: float,
               v: float, horizon: float = 40.0, dt: float = 1e-3) -> float:
    """Erro r - y apos o transitorio, no LTI fechado, para r = v t (B ou D)."""
    A, B, C = axis_matrices(axis, p, l)
    K, ki = design(axis, p, l, zeta, wp, spec.n_int)
    n = len(B)
    Acl = np.zeros((n + spec.n_int, n + spec.n_int))
    Acl[:n, :n] = A - np.outer(B, K)
    Acl[:n, n:] = np.outer(B, ki)
    Acl[n, :n] = -C
    for i in range(1, spec.n_int):
        Acl[n + i, n + i - 1] = 1.0
    bref = np.zeros(n + spec.n_int)
    bref[n] = 1.0                        # xa1' = r - y
    t = np.arange(int(horizon / dt) + 1) * dt
    Z = rk4(lambda ti, z: Acl @ z + bref * v * ti, np.zeros(n + spec.n_int), t)
    return float(v * t[-1] - Z[-1, POS[axis]])
