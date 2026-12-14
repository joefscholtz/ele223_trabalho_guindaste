"""Realimentacao de estados com integrador(es) e ganhos agendados em l.

Subsistemas: x, y -> [xd, thd, x, th];  l -> [ld, l]  (mesma ordem do artigo).
Estados do integrador: xa1' = e, xa2' = xa1, com e = r - y.
Lei:  u = -K x + ki . xa                                   (int, int2)
      u = u_ff - K (x - x_ref) + ki . xa,  xa1' = x_ref - x   (ffint)
Controladores: int = integral, ffint = feedforward + integral,
int2 = integral dupla.  A planta recebe sat(u) (limites por eixo).
Anti-windup por back-calculation, com tempo de rastreio Tt:
      xa1' = e + (sat(u) - u) / (ki1 Tt);   no int2, xa2' = 0 enquanto satura.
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
    name: str           # chave curta (arquivos, macros)
    label: str          # nome no texto e nas legendas
    n_int: int          # numero de integradores
    ff: bool            # feedforward + referencia de estados


SPECS = {s.name: s for s in (Spec("int", "Integral", 1, False),
                              Spec("ffint", "FF + integral", 1, True),
                              Spec("int2", "Integral dupla", 2, False))}
LABELS = {"ffpuro": "FF puro", "ma": "Malha aberta",
          **{k: s.label for k, s in SPECS.items()}}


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


# ------------------------------------------------------------- observador
def observer_poles(axis: str, p: Plant, l: float, zeta: float, wp: float, alpha: float):
    """alpha vezes os polos de malha fechada da planta (atrito, par pendular, -wp)."""
    return alpha * np.asarray(desired_poles(axis, p, l, zeta, wp, 0))


def observer_gain(axis: str, p: Plant, l: float, zeta: float, wp: float, alpha: float):
    """L tal que eig(A - L C) = observer_poles (dual da alocacao de polos)."""
    A, _, C = axis_matrices(axis, p, l)
    return ackermann(A.T, C, observer_poles(axis, p, l, zeta, wp, alpha))


class Observer:
    """Luenberger de ordem plena por subsistema, com L(l) agendado no l medido.

    xh' = A(l) xh + B u + L(l) (y - C xh),  y = posicao da junta, u = sat(u) aplicado
    (no eixo l, u = f_l + m g: o modelo linear do icamento e em torno de -m g).
    """

    def __init__(self, p: Plant, zeta: float, wp: float, alpha: float, points: int = 37):
        self.p, self.alpha = p, alpha
        self.grid = np.linspace(p.l_min, p.l_max, points)
        self.table = {a: np.array([observer_gain(a, p, l, zeta, wp, alpha) for l in self.grid])
                      for a in "xy"}
        self.const_l = observer_gain("l", p, p.l0, zeta, wp, alpha)

    def gain(self, axis: str, l: float) -> np.ndarray:
        if axis == "l":
            return self.const_l
        g = self.grid
        i = int(np.clip(np.searchsorted(g, l) - 1, 0, len(g) - 2))
        w = float(np.clip((l - g[i]) / (g[i + 1] - g[i]), 0.0, 1.0))
        return (1 - w) * self.table[axis][i] + w * self.table[axis][i + 1]

    def derivative(self, sh: np.ndarray, s: np.ndarray, f: np.ndarray,
                   l_sched: float | None = None) -> np.ndarray:
        """d(xh)/dt no mesmo arranjo de s; s so fornece as medidas (x, y, l).

        l_sched: l amostrado usado em A(l) e L(l) (padrao: l medido continuo).
        """
        p = self.p
        l = s[7] if l_sched is None else l_sched
        dsh = np.zeros(10)
        for j, axis in enumerate(AXES):
            idx = IDS[axis]
            A, B, C = axis_matrices(axis, p, l)
            u = f[j] + (p.m * p.g if axis == "l" else 0.0)
            y = s[idx][POS[axis]]
            xh = sh[idx]
            dsh[idx] = A @ xh + B * u + self.gain(axis, l) * (y - C @ xh)
        return dsh


def rest_estimate(s0: np.ndarray) -> np.ndarray:
    """xh(0): repouso nas posicoes medidas (balanco e velocidades desconhecidos)."""
    sh = np.zeros(10)
    sh[5:8] = s0[5:8]
    return sh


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
    """xa(0) que faz u(0) = 0 em equilibrio (int e int2; no ffint xa(0) = 0)."""
    xa = np.zeros((3, spec.n_int))
    if spec.ff:
        return xa
    for j, axis in enumerate(AXES):
        K, ki = gains(axis, s0[7])
        xa[j, -1] = K[POS[axis]] * s0[IDS[axis]][POS[axis]] / ki[-1]
    return xa


def control_law(spec: Spec, gains: Gains, p: Plant, refs: Refs, k: int,
                s: np.ndarray, xa: np.ndarray, lim: np.ndarray | None = None,
                t_track: float | None = None, l_meas: float | None = None):
    """(u[3] comandado, dxa[3, n_int]) com realimentacao de estados completa.

    lim: limites |u| por eixo; t_track: Tt do back-calculation (None: sem anti-windup).
    s pode ser a estimativa; l_meas (l medido) agenda os ganhos (padrao: s[7]).
    """
    l_s = s[7] if l_meas is None else l_meas
    f = np.zeros(3)
    dxa = np.zeros_like(xa)
    ki1 = np.zeros(3)
    for j, axis in enumerate(AXES):
        xt = s[IDS[axis]]
        K, ki = gains(axis, l_s)
        ki1[j] = ki[0]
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
    if lim is not None and t_track is not None:
        d = np.clip(f, -lim, lim) - f
        dxa[:, 0] += d / (ki1 * t_track)
        if spec.n_int == 2:
            dxa[d != 0, 1] = 0.0
    return f, dxa


def simulate(p: Plant, refs: Refs, s0: np.ndarray, *, spec: Spec | None = None,
             gains: Gains | None = None, mode: str = "closed",
             f_max: np.ndarray | None = None, t_track: float | None = None,
             observer: Observer | None = None, sched_rate: float | None = None) -> dict:
    """mode: 'closed' (realimentacao), 'ff' (feedforward puro) ou 'open' (u = 0).

    f_max: limites |f| por eixo (x, y, l); a planta recebe sat(u). F guarda o
    esforco aplicado e U o comandado. t_track: Tt do anti-windup (None: desligado).
    observer: realimenta a estimativa (xh(0) = repouso) em vez do estado medido;
    Shat guarda a estimativa.
    sched_rate: taxa (Hz) com que o l medido e amostrado (ZOH) para agendar K(l), L(l)
    e o A(l) do observador; None: a cada avaliacao do integrador.
    """
    t = refs.t
    dt = t[1] - t[0]
    n_int = spec.n_int if spec else 1
    sh0 = rest_estimate(s0) if observer else s0
    xa0 = initial_integrators(spec, gains, sh0) if mode == "closed" else np.zeros((3, n_int))
    hold = np.array([0.0, 0.0, -p.m * p.g])
    F = np.zeros((len(t), 3))
    U = np.zeros((len(t), 3))
    lim = np.full(3, np.inf) if f_max is None else np.asarray(f_max, dtype=float)
    na = 10 + 3 * n_int
    every = 0 if sched_rate is None else 2 * max(1, int(round(1.0 / (sched_rate * dt))))
    held = {"k": -1, "l": float(s0[7])}

    def fun(ti, z):
        k = int(round(ti / (dt / 2)))
        s, xa = z[:10], z[10:na].reshape(3, n_int)
        sh = z[na:] if observer else s
        if every == 0:
            l_s = s[7]
        else:
            if k % every == 0 and k >= held["k"]:   # 1o estagio do RK4 sobrescreve o 4o
                held["k"], held["l"] = k, float(s[7])
            l_s = held["l"]
        if mode == "closed":
            f, dxa = control_law(spec, gains, p, refs, k, sh, xa,
                                 None if f_max is None else lim, t_track, l_meas=l_s)
        else:
            f, dxa = (refs.UFF[k] if mode == "ff" else hold), np.zeros((3, n_int))
        fs = np.clip(f, -lim, lim)
        if k % 2 == 0:
            U[k // 2], F[k // 2] = f, fs
        out = [dynamics(s, fs, p), dxa.ravel()]
        if observer:
            out.append(observer.derivative(sh, s, fs, l_s))
        return np.concatenate(out)

    z0 = [s0, xa0.ravel()] + ([sh0] if observer else [])
    Z = rk4(fun, np.concatenate(z0), t)
    res = {"t": t, "S": Z[:, :10], "F": F, "U": U, "path": refs.path}
    if observer:
        res["Shat"] = Z[:, na:]
    return res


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
    """Erro r - y apos o transitorio, no LTI fechado, para r = v t (int ou int2)."""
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


# ---------------------------------------------------------------- estresse
def ff_peak(traj, p: Plant, n: int = 3000) -> np.ndarray:
    """max |u_ff| por eixo ao longo da trajetoria."""
    return np.abs([feedforward(traj(ti), p)[0] for ti in np.linspace(0, traj.total, n)]).max(0)


def stress_lambda(traj_for, p: Plant, f_max: np.ndarray, fraction: float) -> float:
    """Menor lambda (T -> lambda T) com max |u_ff| <= fraction * f_max em todos os eixos."""
    fits = lambda lam: np.all(ff_peak(traj_for(lam), p) <= fraction * f_max)
    lo, hi = 0.05, 1.0
    if not fits(hi):
        return hi
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if fits(mid) else (mid, hi)
    return hi
