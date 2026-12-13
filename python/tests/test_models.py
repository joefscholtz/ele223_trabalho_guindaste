import numpy as np
import pytest

from crane.config import load, load_plant
from crane.lti_models import (analytic_response, axis_matrices, modal_form,
                              transfer_function)
from crane.nl_model import (coriolis_matrix, dynamics, energy, gravity_vector,
                            mass_matrix)
from crane.planner import plan, segment_free
from crane.profiles import evaluate
from crane.simulate import rk4, time_grid
from crane.trajectory import Trajectory, feedforward

p = load_plant()
rng = np.random.default_rng(1)


def random_state():
    q = np.array([0.3, 0.2, rng.uniform(0.1, 1.0), *rng.uniform(-0.8, 0.8, 2)])
    return q, rng.uniform(-1, 1, 5)


def test_coriolis_matches_lagrangian():
    """C qd = Mdot qd - d(qd' M qd / 2)/dq, com derivadas numericas de M."""
    h = 1e-6
    for _ in range(50):
        q, qd = random_state()
        dM = [(mass_matrix(q + h * e, p) - mass_matrix(q - h * e, p)) / (2 * h)
              for e in np.eye(5)]
        Mdot = sum(dM[k] * qd[k] for k in range(5))
        expected = Mdot @ qd - 0.5 * np.array([qd @ dM[k] @ qd for k in range(5)])
        assert np.allclose(coriolis_matrix(q, qd, p) @ qd, expected, atol=1e-6)


def test_gravity_is_gradient_of_potential():
    h = 1e-6
    V = lambda q: -p.m * p.g * q[2] * np.cos(q[3]) * np.cos(q[4])
    q, _ = random_state()
    grad = [(V(q + h * e) - V(q - h * e)) / (2 * h) for e in np.eye(5)]
    assert np.allclose(gravity_vector(q, p), grad, atol=1e-6)


def test_energy_conservation():
    free = type(p)(**{**vars(p), "Dx": 1e-12, "Dy": 1e-12, "Dl": 1e-12})
    s0 = np.array([0, 0, 0, 0, 0, 0, 0, 0.55, 0.4, 0.3])
    t = time_grid(3.0, 0.001)
    S = rk4(lambda _, s: dynamics(s, np.array([0, 0, -p.m * p.g]), free), s0, t)
    E = np.array([energy(s, free) for s in S])
    # com fl = -m g o motor de icamento troca trabalho: W = -m g (l - l0)
    total = E + p.m * p.g * (S[:, 7] - S[0, 7])
    assert np.ptp(total) / abs(total[0]) < 1e-6


@pytest.mark.parametrize("axis", ["x", "y", "l"])
def test_analytic_equals_numeric(axis):
    A, B, _ = axis_matrices(axis, p)
    x0 = np.linspace(0.01, 0.04, len(B))
    t = time_grid(2.0, 0.001)
    num = rk4(lambda _, x: A @ x + B * 50.0, x0, t)
    assert np.allclose(analytic_response(axis, t, x0, 50.0, p), num, atol=1e-7)


def test_matches_article():
    lam, V, Bbar, _ = modal_form("x", p)
    assert np.allclose(lam, [0, -0.0197 + 4.2283j, -0.0197 - 4.2283j, -16.6699], atol=1e-4)
    assert np.isclose(V[1, 1], 0.9731, atol=1e-4)
    assert np.isclose(Bbar[0], 4.0393e-4, atol=1e-7)
    num, den = transfer_function("x", p)
    assert np.allclose(den, [1, 16.71, 18.54, 298.0, 0], rtol=1e-3)
    assert np.allclose(num[-3:], [0.006749, 0, 0.1204], rtol=1e-3)


@pytest.mark.parametrize("kind", ["quintic", "poly7"])
def test_profiles_rest_to_rest(kind):
    s = evaluate(kind, np.array([0.0, 1.0]))
    assert np.allclose(s[0], [0, 1]) and np.allclose(s[1:3], 0)


def test_path_is_free():
    sc = load("scenario")
    way = plan(sc, p.l_min, p.l_max)
    for a, b in zip(way[:-1], way[1:]):
        assert segment_free(a, b, sc)
        assert np.allclose(a[:2], b[:2]) or np.isclose(a[2], b[2])


def test_feedforward_inverts_linear_model():
    """u_ff aplicado ao LTI reproduz o estado de referencia (grau 7)."""
    way = np.array([[0.0, 0.0, p.l0], [0.3, 0.2, p.l0]])
    traj = Trajectory(way, np.array([3.0]), "poly7")
    for t in np.linspace(0.1, 2.9, 15):
        u, ref = feedforward(traj(t), p)
        h = 1e-5
        dref = (feedforward(traj(t + h), p)[1] - feedforward(traj(t - h), p)[1]) / (2 * h)
        for axis, ids, i in (("x", [0, 3, 5, 8], 0), ("y", [1, 4, 6, 9], 1)):
            A, B, _ = axis_matrices(axis, p)
            assert np.allclose(A @ ref[ids] + B * u[i], dref[ids], atol=1e-5)
