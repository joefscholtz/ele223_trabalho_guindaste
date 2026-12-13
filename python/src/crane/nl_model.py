"""Modelo nao linear: M(q) qdd + C(q,qd) qd + D qd + g(q) = f.

q = [x, y, l, th_x, th_y];  estado s = [qd, q]  (mesma ordem do artigo).
"""
from __future__ import annotations

import numpy as np

from .config import Plant


def mass_matrix(q: np.ndarray, p: Plant) -> np.ndarray:
    l, tx, ty = q[2], q[3], q[4]
    m = p.m
    sx, cx, sy, cy = np.sin(tx), np.cos(tx), np.sin(ty), np.cos(ty)
    M = np.zeros((5, 5))
    M[0, 0] = p.Mx + m
    M[1, 1] = p.My + m
    M[2, 2] = p.Ml + m
    M[0, 2] = M[2, 0] = m * sx * cy
    M[0, 3] = M[3, 0] = m * l * cx * cy
    M[0, 4] = M[4, 0] = -m * l * sx * sy
    M[1, 2] = M[2, 1] = m * sy
    M[1, 4] = M[4, 1] = m * l * cy
    M[3, 3] = m * l**2 * cy**2
    M[4, 4] = m * l**2
    return M


def coriolis_matrix(q: np.ndarray, qd: np.ndarray, p: Plant) -> np.ndarray:
    l, tx, ty = q[2], q[3], q[4]
    ld, txd, tyd = qd[2], qd[3], qd[4]
    m = p.m
    sx, cx, sy, cy = np.sin(tx), np.cos(tx), np.sin(ty), np.cos(ty)
    C = np.zeros((5, 5))
    C[0, 2] = m * cx * cy * txd - m * sx * sy * tyd
    C[0, 3] = m * cx * cy * ld - m * l * sx * cy * txd - m * l * cx * sy * tyd
    C[0, 4] = -m * sx * sy * ld - m * l * cx * sy * txd - m * l * sx * cy * tyd
    C[1, 2] = m * cy * tyd
    C[1, 4] = m * cy * ld - m * l * sy * tyd
    C[2, 3] = -m * l * cy**2 * txd
    C[2, 4] = -m * l * tyd
    C[3, 2] = m * l * cy**2 * txd
    C[3, 3] = m * l * cy**2 * ld - m * l**2 * sy * cy * tyd
    C[3, 4] = -m * l**2 * sy * cy * txd
    C[4, 2] = m * l * tyd
    C[4, 3] = m * l**2 * cy * sy * txd
    C[4, 4] = m * l * ld
    return C


def gravity_vector(q: np.ndarray, p: Plant) -> np.ndarray:
    l, tx, ty = q[2], q[3], q[4]
    mg = p.m * p.g
    return np.array([
        0.0,
        0.0,
        -mg * np.cos(tx) * np.cos(ty),
        mg * l * np.sin(tx) * np.cos(ty),
        mg * l * np.cos(tx) * np.sin(ty),
    ])


def damping_matrix(p: Plant) -> np.ndarray:
    return np.diag([p.Dx, p.Dy, p.Dl, 0.0, 0.0])


def dynamics(s: np.ndarray, f: np.ndarray, p: Plant) -> np.ndarray:
    """ds/dt para o esforco f = [fx, fy, fl]."""
    qd, q = s[:5], s[5:]
    force = np.array([f[0], f[1], f[2], 0.0, 0.0])
    rhs = (force - coriolis_matrix(q, qd, p) @ qd - damping_matrix(p) @ qd
           - gravity_vector(q, p))
    return np.concatenate([np.linalg.solve(mass_matrix(q, p), rhs), qd])


def energy(s: np.ndarray, p: Plant) -> float:
    qd, q = s[:5], s[5:]
    kinetic = 0.5 * qd @ mass_matrix(q, p) @ qd
    return float(kinetic - p.m * p.g * q[2] * np.cos(q[3]) * np.cos(q[4]))


def load_position(q: np.ndarray) -> np.ndarray:
    """Posicao da carga (x, y, z); q pode ser (5,) ou (N, 5)."""
    x, y, l, tx, ty = np.moveaxis(np.asarray(q), -1, 0)
    return np.stack([
        x + l * np.sin(tx) * np.cos(ty),
        y + l * np.sin(ty),
        -l * np.cos(tx) * np.cos(ty),
    ], axis=-1)


def pendulum_dynamics(state: np.ndarray, act: np.ndarray, p: Plant) -> np.ndarray:
    """Balanco com as juntas atuadas prescritas.

    state = [thd_x, thd_y, th_x, th_y];  act = [[x,y,l], [xd,yd,ld], [xdd,ydd,ldd]].
    """
    q = np.array([*act[0], state[2], state[3]])
    qd = np.array([*act[1], state[0], state[1]])
    M = mass_matrix(q, p)
    h = coriolis_matrix(q, qd, p) @ qd + gravity_vector(q, p)
    thdd = np.linalg.solve(M[3:, 3:], -h[3:] - M[3:, :3] @ act[2])
    return np.array([thdd[0], thdd[1], state[0], state[1]])


def inverse_dynamics(q, qd, qdd, p: Plant) -> np.ndarray:
    """Forcas [fx, fy, fl] necessarias para uma trajetoria q(t)."""
    f = (mass_matrix(q, p) @ qdd + coriolis_matrix(q, qd, p) @ qd
         + damping_matrix(p) @ qd + gravity_vector(q, p))
    return f[:3]
