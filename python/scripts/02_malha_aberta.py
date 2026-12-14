"""Malha aberta: analitico x LTI x qLPV x nao linear."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane.config import config_hash, load, load_plant
from crane.export import out_path, write_csv, write_grouped_table
from crane.lti_models import analytic_response, axis_matrices, qlpv_dynamics
from crane.nl_model import dynamics
from crane.simulate import rk4, time_grid

p = load_plant()
ol = load("open_loop", ("horizon", "free_response", "step_response"))
sim = load("sim", ("dt", "csv_points"))
tag = config_hash("plant", "open_loop", "sim")
t = time_grid(ol["horizon"], sim["dt"])

IDS = {"x": [0, 3, 5, 8], "y": [1, 4, 6, 9], "l": [2, 7]}
NAMES = ["xd", "yd", "ld", "thxd", "thyd", "x", "y", "l", "thx", "thy"]


def run(name, l, theta0_deg=0.0, fx=0.0, fy=0.0, dfl=0.0):
    s0 = np.zeros(10)
    s0[7] = l
    s0[8] = s0[9] = np.radians(theta0_deg)
    f = np.array([fx, fy, -p.m * p.g + dfl])
    nl = rk4(lambda _, s: dynamics(s, f, p), s0, t)
    qlpv = rk4(lambda _, s: qlpv_dynamics(s, f, p), s0, t)
    # LTI em l inicial: solucao fechada por modos
    lti = np.zeros_like(nl)
    for axis, u in (("x", fx), ("y", fy), ("l", dfl)):
        x0 = s0[IDS[axis]].copy()
        lti[:, IDS[axis]] = analytic_response(axis, t, x0, u, p, l)
    cols = {"t": t}
    for label, data in (("nl", nl), ("qlpv", qlpv), ("lti", lti)):
        for i, n in enumerate(NAMES):
            cols[f"{n}_{label}"] = data[:, i]
    write_csv(f"ma_{name}", cols, tag, sim["csv_points"])

    fig, ax = plt.subplots(5, 1, figsize=(8, 10), sharex=True)
    for a, i in zip(ax, (5, 6, 7, 8, 9)):
        scale = 180 / np.pi if i >= 8 else 1.0
        for data, label, style in ((nl, "NL", "-"), (qlpv, "qLPV", "--"), (lti, "LTI", ":")):
            a.plot(t, data[:, i] * scale, style, label=label, lw=1)
        a.set_ylabel(NAMES[i] + (" [deg]" if i >= 8 else " [m]"))
    ax[0].legend(ncol=3)
    ax[0].set_title(name)
    ax[-1].set_xlabel("t [s]")
    fig.tight_layout()
    fig.savefig(out_path("figs", f"ma_{name}.png"), dpi=110)
    plt.close(fig)

    err = lambda a, b, i: float(np.sqrt(np.mean((a[:, i] - b[:, i]) ** 2)))
    deg = 180 / np.pi
    # RMSE contra o NL: posicoes em mm, angulos em graus, (LTI, qLPV)
    row = {"x": [1000 * err(nl, lti, 5), 1000 * err(nl, qlpv, 5),
                 deg * err(nl, lti, 8), deg * err(nl, qlpv, 8)],
           "y": [1000 * err(nl, lti, 6), 1000 * err(nl, qlpv, 6),
                 deg * err(nl, lti, 9), deg * err(nl, qlpv, 9)],
           "l": [1000 * err(nl, lti, 7), 1000 * err(nl, qlpv, 7)]}
    print(f"{name:28s} x: {row['x'][0]:.2e}/{row['x'][1]:.2e} mm   thx: {row['x'][2]:.3f}/"
          f"{row['x'][3]:.3f} deg   y: {row['y'][0]:.2e}/{row['y'][1]:.2e} mm   "
          f"l: {row['l'][0]:.3f}/{row['l'][1]:.3f} mm   l final NL={nl[-1, 7]:.3f}")
    return row


print("caso: RMSE contra o NL (LTI / qLPV)")
# grupos de ensaios; os codigos (L1, D1, I1, ...) sao explicados no texto
groups = {"Entrada zero": [], "Degrau": [], "Içamento": []}
for th in ol["free_response"]["theta0_deg"]:
    for l in ol["free_response"]["l"]:
        groups["Entrada zero"].append(run(f"livre_th{th}_l{int(round(l * 100)):03d}", l, th))
st = ol["step_response"]
groups["Degrau"].append(run("degrau_fx", st["l"], fx=st["fx"]))
groups["Degrau"].append(run("degrau_fy", st["l"], fy=st["fy"]))
for d in st["dfl"]:
    groups["Degrau"].append(run(f"degrau_fl_{'mais' if d > 0 else 'menos'}", st["l"], dfl=d))
hs = ol["hoist_during_swing"]
for d in hs["dfl"]:
    groups["Içamento"].append(run(f"icando_{'desce' if d > 0 else 'sobe'}", hs["l"],
                                  hs["theta0_deg"], dfl=d))

codes = {"Entrada zero": "L", "Degrau": "D", "Içamento": "I"}
for axis in "xyl":
    header = ["Ensaio", "Caso", f"${axis}$ LTI", f"${axis}$ qLPV"]
    if axis != "l":
        header += [rf"$\theta_{axis}$ LTI", rf"$\theta_{axis}$ qLPV"]
    write_grouped_table(f"malha_aberta_rmse_{axis}", header,
                        [(g, [[f"{codes[g]}{k + 1}"] + r[axis] for k, r in enumerate(rows)])
                         for g, rows in groups.items()], tag)
