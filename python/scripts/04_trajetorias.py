"""Compara os perfis SEM controlador.

A) juntas atuadas seguem o perfil exatamente; so o balanco eh integrado (NL).
B) feedforward puro (u_ff por planicidade) aplicado ao NL completo.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane.config import config_hash, force_limits, load, load_plant
from crane.export import out_path, write_csv, write_metric_macros, write_table
from crane.nl_model import dynamics, inverse_dynamics, load_position, pendulum_dynamics
from crane.planner import clearance, plan
from crane.profiles import PROFILES
from crane.simulate import rk4, time_grid
from crane.trajectory import Trajectory, durations, feedforward

p = load_plant()
sc = load("scenario")
tc = load("trajectory", ("limits", "timing", "trapezoid_beta", "stress"))
sim = load("sim")
tag = config_hash("plant", "scenario", "trajectory", "sim")
way = plan(sc, p.l_min, p.l_max)
T = durations(way, p, tc, force_limits())
beta = tc["trapezoid_beta"]
DEG = 180 / np.pi
print("duracoes [s]:", T, " total:", round(T.sum(), 1))


def min_clearance(q):
    return float(clearance(load_position(q), sc, sc["load_radius"], sc["load_radius"]).min())


def prescribed(traj, t):
    def fun(ti, s):
        return pendulum_dynamics(s, traj(ti)[:3], p)
    th = rk4(fun, np.zeros(4), t)
    ref = traj.sample(t)
    q = np.column_stack([ref[:, 0], th[:, 2], th[:, 3]])
    qd = np.column_stack([ref[:, 1], th[:, 0], th[:, 1]])
    forces = []
    for k in range(0, len(t), 10):
        thdd = fun(t[k], th[k])[:2]
        qdd = np.concatenate([ref[k, 2], thdd])
        forces.append(inverse_dynamics(q[k], qd[k], qdd, p))
    return q, ref, np.array(forces)


def pure_feedforward(traj, t):
    s0 = np.zeros(10)
    s0[5:8] = traj.way[0]
    S = rk4(lambda ti, s: dynamics(s, feedforward(traj(ti), p)[0], p), s0, t)
    ref = traj.sample(t)
    u = np.array([feedforward(r, p)[0] for r in ref[::10]])
    return S[:, 5:], ref, u


def evaluate_case(name, q, ref, forces, t):
    pos = load_position(q)
    # erro da carga em x, y e erro de junta em l
    e = np.column_stack([pos[:, 0] - ref[:, 0, 0], pos[:, 1] - ref[:, 0, 1],
                         q[:, 2] - ref[:, 0, 2]])
    after = t >= t[-1] - sim["settle_after_stop"]
    m = {
        "rmse_x": 1000 * np.sqrt(np.mean(e[:, 0] ** 2)),
        "rmse_y": 1000 * np.sqrt(np.mean(e[:, 1] ** 2)),
        "rmse_l": 1000 * np.sqrt(np.mean(e[:, 2] ** 2)),
        "max_x": 1000 * np.abs(e[:, 0]).max(),
        "max_y": 1000 * np.abs(e[:, 1]).max(),
        "max_l": 1000 * np.abs(e[:, 2]).max(),
        "max_thx": DEG * np.abs(q[:, 3]).max(),
        "max_thy": DEG * np.abs(q[:, 4]).max(),
        "residual": DEG * np.abs(q[after, 3:]).max(),
        "folga": 1000 * min_clearance(q),
        "fx": np.abs(forces[:, 0]).max(),
        "fy": np.abs(forces[:, 1]).max(),
        "fl": np.abs(forces[:, 2]).max(),
    }
    cols = {"t": t, "x": q[:, 0], "y": q[:, 1], "l": q[:, 2], "thx": DEG * q[:, 3],
            "thy": DEG * q[:, 4], "xm": pos[:, 0], "ym": pos[:, 1], "zm": pos[:, 2],
            "xd": ref[:, 0, 0], "yd": ref[:, 0, 1], "ld": ref[:, 0, 2],
            "ex": 1000 * e[:, 0], "ey": 1000 * e[:, 1], "el": 1000 * e[:, 2]}
    write_csv(name, cols, tag, sim["csv_points"])
    return {k: float(v) for k, v in m.items()}


def run(kind, lam, mode):
    traj = Trajectory(way, T * lam, kind, beta)
    t = time_grid(traj.total + sim["settle_after_stop"], sim["dt"] * (2 if mode == "junta" else 1))
    q, ref, f = (prescribed if mode == "junta" else pure_feedforward)(traj, t)
    return t, q, ref, f


def max_ref_angle(lam):
    traj = Trajectory(way, T * lam, "poly7", beta)
    acc = traj.sample(np.linspace(0, traj.total, 4000))[:, 2, :2]
    return DEG * np.abs(acc).max() / p.g


# estresse: angulo de referencia escala com 1/lambda^2
lam_stress = float(np.sqrt(max_ref_angle(1.0) / tc["stress"]["target_theta_deg"]))
print(f"lambda de estresse: {lam_stress:.3f}")

results, curves, macros = {}, {}, {}
cases = [(k, "junta", "nominal", 1.0) for k in PROFILES]
cases += [(k, "junta", "estresse", lam_stress) for k in PROFILES]
cases += [(k, "uff", s, l) for k in ("quintic", "poly7")
          for s, l in (("nominal", 1.0), ("estresse", lam_stress))]
for kind, mode, scen, lam in cases:
    name = f"{mode}_{scen}_{kind}"
    t, q, ref, f = run(kind, lam, mode)
    results[name] = evaluate_case(name, q, ref, f, t)
    curves[name] = (t, q, ref)
    macros.update({f"{name}-{k}": v for k, v in results[name].items()})
    r = results[name]
    print(f"{name:26s} th=({r['max_thx']:.2f},{r['max_thy']:.2f})deg res={r['residual']:.3f} "
          f"RMSE xyl=({r['rmse_x']:.2f},{r['rmse_y']:.2f},{r['rmse_l']:.2f})mm "
          f"folga={r['folga']:.0f}mm F=({r['fx']:.0f},{r['fy']:.0f},{r['fl']:.0f})N")

write_metric_macros("metricas_trajetorias", macros, tag)
keys = ["rmse_x", "rmse_y", "rmse_l", "max_x", "max_y", "max_l", "max_thx",
        "max_thy", "residual", "folga", "fx", "fy"]
header = ["Caso", "RMSE $x$ (mm)", "RMSE $y$ (mm)", "RMSE $l$ (mm)", "máx $e_x$ (mm)",
          "máx $e_y$ (mm)", "máx $e_l$ (mm)", r"máx $\theta_x$ ($^\circ$)",
          r"máx $\theta_y$ ($^\circ$)", r"$\theta$ res. ($^\circ$)", "folga (mm)",
          "$f_x$ (N)", "$f_y$ (N)"]
write_table("trajetorias", header,
            [[n.replace("_", r"\_")] + [r[k] for k in keys] for n, r in results.items()], tag)

for mode in ("junta", "uff"):
    for scen in ("nominal", "estresse"):
        names = [n for n in curves if n.startswith(f"{mode}_{scen}")]
        fig, ax = plt.subplots(5, 1, figsize=(8, 11), sharex=True)
        for n in names:
            t, q, ref = curves[n]
            pos = load_position(q)
            label = n.split("_")[-1]
            for a, data in zip(ax, (pos[:, 0], pos[:, 1], q[:, 2], DEG * q[:, 3], DEG * q[:, 4])):
                a.plot(t, data, lw=1, label=label)
        t, q, ref = curves[names[-1]]
        for i in range(3):
            ax[i].plot(t, ref[:, 0, i], "k:", lw=1, label="plano")
        for a, lab in zip(ax, ("x carga [m]", "y carga [m]", "l [m]", "th_x [deg]", "th_y [deg]")):
            a.set_ylabel(lab)
        ax[0].legend(ncol=4)
        ax[0].set_title(f"{mode} - {scen}")
        ax[-1].set_xlabel("t [s]")
        fig.tight_layout()
        fig.savefig(out_path("figs", f"{mode}_{scen}.png"), dpi=110)
        plt.close(fig)
