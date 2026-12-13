"""Subsistemas desacoplados (LTI / qLPV), forma modal e solucao analitica."""

from __future__ import annotations

import numpy as np
from scipy import signal

from .config import Plant


def axis_matrices(axis: str, p: Plant, l: float | None = None):
    """(A, B, C) do subsistema 'x', 'y' ou 'l'."""
    if axis == "l":
        M = p.Ml + p.m
        A = np.array([[-p.Dl / M, 0.0], [1.0, 0.0]])
        return A, np.array([1.0 / M, 0.0]), np.array([0.0, 1.0])
    l = p.l0 if l is None else l
    M, D = (p.Mx, p.Dx) if axis == "x" else (p.My, p.Dy)
    A = np.array(
        [
            [-D / M, 0.0, 0.0, p.m * p.g / M],
            [D / (M * l), 0.0, 0.0, -p.g * (M + p.m) / (M * l)],
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
        ]
    )
    B = np.array([1.0 / M, -1.0 / (M * l), 0.0, 0.0])
    return A, B, np.array([0.0, 0.0, 1.0, 0.0])


def transfer_function(axis: str, p: Plant, l: float | None = None):
    A, B, C = axis_matrices(axis, p, l)
    num, den = signal.ss2tf(A, B[:, None], C[None, :], np.zeros((1, 1)))
    num = np.where(np.abs(num[0]) < 1e-10, 0.0, num[0])
    den = np.where(np.abs(den) < 1e-10, 0.0, den)
    return num, den


def modal_form(axis: str, p: Plant, l: float | None = None):
    """(lambda, V, Bbar, Cbar) com a mesma ordem e normalizacao do artigo."""
    A, B, C = axis_matrices(axis, p, l)
    lam, V = np.linalg.eig(A)

    # ordem: 0, par complexo (+j, -j), reais negativos
    def key(i):
        z = lam[i]
        if abs(z) < 1e-9:
            return (0, 0.0)
        if abs(z.imag) > 1e-9:
            return (1, -z.imag)
        return (2, z.real)

    idx = sorted(range(len(lam)), key=key)
    lam, V = lam[idx], V[:, idx].astype(complex)
    for k in range(len(lam)):
        if abs(lam[k]) < 1e-9:
            ref = 1 if axis == "l" else 2  # componente de posicao = +1
            lam[k] = 0.0
        else:
            ref = 0 if axis == "l" else 1  # normalizacao de fase
        V[:, k] /= V[ref, k] / abs(V[ref, k])
    return lam, V, np.linalg.solve(V, B), C @ V


def analytic_response(
    axis: str, t: np.ndarray, x0: np.ndarray, u: float, p: Plant, l: float | None = None
) -> np.ndarray:
    """Solucao fechada para entrada degrau u (constante) e estado inicial x0.

    z_i(t) = exp(l_i t) z_i(0) + (exp(l_i t) - 1)/l_i * b_i u   (l_i != 0)
    z_i(t) = z_i(0) + b_i u t                                    (l_i == 0)
    """
    lam, V, Bbar, _ = modal_form(axis, p, l)
    z0 = np.linalg.solve(V, x0.astype(complex))
    Z = np.empty((len(t), len(lam)), dtype=complex)
    for i, li in enumerate(lam):
        forced = t if li == 0 else np.expm1(li * t) / li
        Z[:, i] = np.exp(li * t) * z0[i] + forced * Bbar[i] * u
    return (Z @ V.T).real


def ctrb_obsv(axis: str, p: Plant, l: float | None = None):
    """(posto ctrb, cond ctrb, posto obsv, cond obsv)."""
    A, B, C = axis_matrices(axis, p, l)
    n = len(B)
    W = np.column_stack([np.linalg.matrix_power(A, k) @ B for k in range(n)])
    O = np.vstack([C @ np.linalg.matrix_power(A, k) for k in range(n)])
    return (
        np.linalg.matrix_rank(W),
        np.linalg.cond(W),
        np.linalg.matrix_rank(O),
        np.linalg.cond(O),
    )


def pbh(axis: str, p: Plant, l: float | None = None):
    """Teste PBH em cada autovalor de A.

    Retorna [(lambda, posto [lambda I - A | B], posto [lambda I - A ; C])].
    """
    A, B, C = axis_matrices(axis, p, l)
    n = len(B)
    out = []
    for lam in modal_form(axis, p, l)[0]:
        M = lam * np.eye(n) - A
        out.append(
            (
                lam,
                int(np.linalg.matrix_rank(np.column_stack([M, B]))),
                int(np.linalg.matrix_rank(np.vstack([M, C]))),
            )
        )
    return out


def qlpv_dynamics(s: np.ndarray, f: np.ndarray, p: Plant) -> np.ndarray:
    """Os tres subsistemas juntos, com A(l) usando o l instantaneo.

    s no mesmo formato do modelo nao linear: [qd(5), q(5)].
    """
    l = s[7]
    ds = np.zeros(10)
    for axis, ids, force in (("x", [0, 3, 5, 8], f[0]), ("y", [1, 4, 6, 9], f[1])):
        A, B, _ = axis_matrices(axis, p, l)
        ds[ids] = A @ s[ids] + B * force
    A, B, _ = axis_matrices("l", p)
    ds[[2, 7]] = A @ s[[2, 7]] + B * (f[2] + p.m * p.g)
    return ds
