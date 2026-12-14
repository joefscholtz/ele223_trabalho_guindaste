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
        assert ramp_error(SPECS["int"], axis, p, p.l0, ZETA, WP, v) == pytest.approx(v * tau, rel=1e-3)
        assert abs(ramp_error(SPECS["int2"], axis, p, p.l0, ZETA, WP, v)) < 1e-6


@pytest.mark.parametrize("name", ["int", "int2"])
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
    res = simulate(p, refs, s0, spec=SPECS["ffint"], gains=Gains(p, ZETA, WP, 1))
    m, _, _ = metrics(res, sc, 1.0)
    assert max(m["max_x"], m["max_y"], m["max_l"]) < 0.5     # mm


def test_regulation_damps_initial_swing():
    refs = hold_refs(np.array([0.1, 0.1, 0.7]), p, 0.001, 4.0)
    s0 = np.zeros(10)
    s0[5:8] = [0.1, 0.1, 0.7]
    s0[8:10] = np.radians(3.0)
    res = simulate(p, refs, s0, spec=SPECS["int"], gains=Gains(p, ZETA, WP, 1))
    assert settling_time(res["t"], res["S"][:, 5:], 0.3) < 2.5
    open_loop = simulate(p, refs, s0, mode="open")
    assert settling_time(open_loop["t"], open_loop["S"][:, 5:], 0.3) > 3.9


def test_saturation_limits_applied_effort():
    refs = hold_refs(np.array([0.1, 0.1, 0.7]), p, 0.001, 1.0)
    s0 = np.zeros(10)
    s0[5:8] = [0.1, 0.1, 0.7]
    s0[8:10] = np.radians(3.0)
    lim = np.array([100.0, 150.0, 80.0])
    res = simulate(p, refs, s0, spec=SPECS["int"], gains=Gains(p, ZETA, WP, 1), f_max=lim)
    assert np.all(np.abs(res["F"]) <= lim + 1e-9)
    assert np.any(np.abs(res["U"][:, 0]) > lim[0])          # comando realmente satura


def test_antiwindup_reduces_overshoot_of_double_integral():
    """Degrau grande com integral dupla: o back-calculation reduz o overshoot em l."""
    start = np.array([0.1, 0.1, 0.85])
    target = start + np.array([0.3, 0.3, -0.15])
    refs = hold_refs(target, p, 0.001, 6.0)
    s0 = np.zeros(10)
    s0[5:8] = start
    g = Gains(p, ZETA, WP, 2)
    lim = np.array([1000.0, 1500.0, 800.0])
    over = []
    for tt in (None, 1 / WP):
        res = simulate(p, refs, s0, spec=SPECS["int2"], gains=g, f_max=lim, t_track=tt)
        over.append((target[2] - res["S"][:, 7]).max())
    assert over[1] < 0.8 * over[0]


def test_stress_lambda_fits_feedforward_in_saturation():
    from crane.control import ff_peak, stress_lambda
    way = np.array([[0.1, 0.1, 0.7], [0.6, 0.4, 0.7]])
    tf = lambda lam: Trajectory(way, np.array([3.0]) * lam, "poly7")
    lim = np.array([1000.0, 1500.0, 800.0])
    lam = stress_lambda(tf, p, lim, 0.8)
    assert np.all(ff_peak(tf(lam), p) <= 0.8 * lim + 1e-6)
    assert np.any(ff_peak(tf(0.98 * lam), p) > 0.8 * lim)


@pytest.mark.parametrize("axis", ["x", "y", "l"])
def test_observer_pole_placement(axis):
    from crane.control import observer_gain, observer_poles
    from crane.lti_models import axis_matrices
    for l in (0.1, 0.55, 1.0):
        A, _, C = axis_matrices(axis, p, l)
        L = observer_gain(axis, p, l, ZETA, WP, 5.0)
        eig = np.linalg.eigvals(A - np.outer(L, C))
        for d in observer_poles(axis, p, l, ZETA, WP, 5.0):
            assert np.min(np.abs(eig - d)) < 1e-6 * max(1.0, abs(d))


def test_observer_recovers_unknown_swing():
    from crane.control import Observer
    refs = hold_refs(np.array([0.1, 0.1, 0.7]), p, 0.001, 3.0)
    s0 = np.zeros(10)
    s0[5:8] = [0.1, 0.1, 0.7]
    s0[8:10] = np.radians(3.0)
    res = simulate(p, refs, s0, spec=SPECS["ffint"], gains=Gains(p, ZETA, WP, 1),
                   observer=Observer(p, ZETA, WP, 5.0))
    err = np.abs(res["Shat"] - res["S"])
    assert err[0, 8] == pytest.approx(np.radians(3.0))
    assert err[-500:, 8:10].max() < np.radians(0.01)
    assert settling_time(res["t"], res["S"][:, 5:], 0.3) < 3.0


def test_schedule_rate_holds_l_and_matches_continuous():
    """l amostrado (ZOH) a 1 kHz ~ continuo (micrometros); a 10 Hz difere pouco (< 5 mm)."""
    way = np.array([[0.2, 0.2, 0.9], [0.2, 0.2, 0.5]])          # so icamento: l varia
    traj = Trajectory(way, np.array([2.0]), "poly7")
    refs = trajectory_refs(traj, p, 0.001, 1.0)
    s0 = np.zeros(10)
    s0[5:8] = way[0]
    s0[8] = np.radians(2.0)
    g = Gains(p, ZETA, WP, 1)
    sc = load("scenario")
    out = {r: simulate(p, refs, s0, spec=SPECS["int"], gains=g, sched_rate=r) for r in (None, 1000.0, 10.0)}
    assert np.abs(out[None]["S"] - out[1000.0]["S"]).max() < 1e-4
    assert np.abs(out[None]["F"] - out[10.0]["F"]).max() > 1.0      # o ZOH age de fato
    assert np.abs(out[None]["S"] - out[10.0]["S"]).max() < 5e-3


def test_durations_respect_force_fraction():
    from crane.config import force_limits
    from crane.trajectory import durations, ff_peak
    tc = load("trajectory")
    fm = force_limits()
    assert np.allclose(fm, [31.05 * 23, 33.32 * 23, 8.22 * 23])
    way = np.array([[0.1, 0.1, 0.85], [0.1, 0.1, 0.7], [0.6, 0.4, 0.7]])
    T = durations(way, p, tc, fm)
    tr = Trajectory(way, T, "poly7", tc["trapezoid_beta"])
    assert np.all(ff_peak(tr, p) <= tc["limits"]["force_fraction"] * fm + 1e-6)
