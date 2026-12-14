import numpy as np
import pytest

from crane.config import load, load_plant
from crane.control import (DEG, POS, SPECS, Gains, augmented, control_law, design,
                           desired_poles, hold_refs, lag_time, metrics, ramp_error,
                           settling_time, simulate, trajectory_refs)
from crane.trajectory import Trajectory

p = load_plant()
ZETA, WP = 0.7, 3.0


@pytest.mark.parametrize("axis", ["x", "y", "l"])
@pytest.mark.parametrize("n_int", [1, 2])
def test_pole_placement(axis, n_int):
    for l in (0.1, 0.3, 0.55, 0.85, 1.0):
        Aa, Ba = augmented(axis, p, l, n_int)
        K, ki = design(axis, p, l, ZETA, WP, n_int)
        eig = np.linalg.eigvals(Aa - np.outer(Ba, np.concatenate([K, -ki])))
        for d in desired_poles(axis, p, l, ZETA, WP, n_int):
            assert np.min(np.abs(eig - d)) < 1e-3       # polo multiplo: tolerancia maior
        assert eig.real.max() < 0


def test_scheduled_gains_stabilize_frozen_l():
    """Ganhos interpolados entre pontos da grade ainda estabilizam o sistema congelado."""
    for n_int in (1, 2):
        g = Gains(p, ZETA, WP, n_int)
        for axis in "xy":
            for l in np.linspace(0.1, 1.0, 61) + 0.0123:
                l = min(l, 1.0)
                K, ki = g(axis, l)
                Aa, Ba = augmented(axis, p, l, n_int)
                eig = np.linalg.eigvals(Aa - np.outer(Ba, np.concatenate([K, -ki])))
                assert eig.real.max() < -2.0


def test_interpolation_error_is_small():
    g = Gains(p, ZETA, WP, 1)
    mid = 0.5 * (g.grid[10] + g.grid[11])
    K, ki = g("x", mid)
    K2, ki2 = design("x", p, mid, ZETA, WP, 1)
    assert np.allclose(np.concatenate([K, ki]), np.concatenate([K2, ki2]), rtol=2e-3)


def test_ramp_error_matches_formula():
    for axis, v in (("x", 0.25), ("y", 0.25), ("l", 0.15)):
        tau = lag_time(desired_poles(axis, p, p.l0, ZETA, WP, 1))
        assert ramp_error(SPECS["B"], axis, p, p.l0, ZETA, WP, v) == pytest.approx(v * tau, rel=1e-3)
        assert abs(ramp_error(SPECS["D"], axis, p, p.l0, ZETA, WP, v)) < 1e-6


@pytest.mark.parametrize("name", ["B", "D"])
def test_precharged_integrator_gives_zero_effort_at_start(name):
    spec = SPECS[name]
    gains = Gains(p, ZETA, WP, spec.n_int)
    refs = hold_refs(np.array([0.08, 0.10, 0.85]), p, 0.001, 0.01)
    s0 = np.zeros(10)
    s0[5:8] = [0.08, 0.10, 0.85]
    from crane.control import initial_integrators
    f, _ = control_law(spec, gains, p, refs, 0, s0, initial_integrators(spec, gains, s0))
    assert np.allclose(f, [0.0, 0.0, -p.m * p.g], atol=1e-6)


def test_feedforward_controller_tracks_reference_in_nl():
    way = np.array([[0.1, 0.1, 0.7], [0.4, 0.3, 0.7]])
    traj = Trajectory(way, np.array([3.0]), "poly7")
    refs = trajectory_refs(traj, p, 0.001, 1.0)
    s0 = np.zeros(10)
    s0[5:8] = way[0]
    sc = load("scenario")
    res = simulate(p, refs, s0, spec=SPECS["C"], gains=Gains(p, ZETA, WP, 1))
    m, _, _ = metrics(res, sc, 1.0)
    assert max(m["max_x"], m["max_y"], m["max_l"]) < 0.5     # mm


def test_regulation_damps_initial_swing():
    refs = hold_refs(np.array([0.1, 0.1, 0.7]), p, 0.001, 4.0)
    s0 = np.zeros(10)
    s0[5:8] = [0.1, 0.1, 0.7]
    s0[8:10] = np.radians(3.0)
    res = simulate(p, refs, s0, spec=SPECS["B"], gains=Gains(p, ZETA, WP, 1))
    assert settling_time(res["t"], res["S"][:, 5:], 0.3) < 2.5
    open_loop = simulate(p, refs, s0, mode="open")
    assert settling_time(open_loop["t"], open_loop["S"][:, 5:], 0.3) > 3.9
