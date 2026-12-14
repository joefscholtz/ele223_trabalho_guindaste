"""Observador de Luenberger L(l) no controlador FF + integral: varredura de alpha
e comparacao final (malha aberta x MF com estados x MF com observador, alpha escolhido).

Polos do observador = alpha * (atrito, par pendular, -omega_p) de malha fechada.
Casos: regulacao com theta0 desconhecido (xh(0) = repouso), trajetorias nominal e
estresse partindo do repouso e nominal partindo com theta0 desconhecido. 'estados' = realimentacao com o estado medido.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane.config import config_hash, force_limits, load, load_plant
from crane.control import (DEG, SPECS, Gains, Observer, hold_refs, metrics, observer_poles,
                           settling_time, simulate, stress_lambda, trajectory_refs)
from crane.export import (fixed, out_path, write_csv, write_grouped_table, write_metric_macros,
                          write_table)
from crane.planner import plan
from crane.trajectory import Trajectory, durations

p = load_plant()
sc = load("scenario")
tc = load("trajectory", ("limits", "timing", "trapezoid_beta"))
sim = load("sim")
cc = load("control", ("poles", "schedule", "regulation", "antiwindup", "stress",
                      "observer"))
tag = config_hash("plant", "scenario", "trajectory", "sim", "control")
zeta, wp = cc["poles"]["zeta"], cc["poles"]["omega_p"]
dt, settle, pts = sim["dt"], sim["settle_after_stop"], cc["schedule"]["points"]
f_max = force_limits()
t_track = cc["antiwindup"]["t_track"]
alphas = cc["observer"]["alphas"]
alpha = cc["observer"]["alpha"]
assert alpha in alphas, "o alpha escolhido deve estar na varredura"
chosen = f"a{alpha:g}"
rg = cc["regulation"]

way = plan(sc, p.l_min, p.l_max)
T = durations(way, p, tc, force_limits())
traj_for = lambda lam: Trajectory(way, T * lam, "poly7", tc["trapezoid_beta"])
lam_stress = stress_lambda(traj_for, p, f_max, cc["stress"]["ff_fraction"])
spec = SPECS["ffint"]
gains = Gains(p, zeta, wp, spec.n_int, pts)
observers = {f"a{a:g}": Observer(p, zeta, wp, a, pts) for a in alphas}
label = lambda v: "estados" if v == "estados" else f"alpha = {v[1:]}"

# ------------------------------------------------------- ganhos e polos
print("polos do observador e ganho L (eixo x)")
rows = []
for a in alphas:
    for l in (p.l_min, p.l0, p.l_max):
        L = observers[f"a{a:g}"].gain("x", l)
        pol = observer_poles("x", p, l, zeta, wp, a)
        print(f"  alpha = {a:4.1f}  l = {l:.2f}  polos = {np.round(pol, 1)}  L = {L.round(1)}"
              f"  |L| = {np.linalg.norm(L):.3g}")
        rows.append([f"{a:g}", l, pol[0].real, abs(pol[1].real), abs(pol[1].imag), pol[3].real,
                     np.linalg.norm(L)])
write_table("observador_ganhos", [r"$\alpha$", "$l$ (m)", "atrito", r"$-\mathrm{Re}$ par",
                                  r"$\mathrm{Im}$ par", "posição", r"$\|L\|$"], rows, tag)

# ------------------------------------------------------------ simulacoes
s0 = np.zeros(10)
s0[5:8] = way[0]
s0r = s0.copy()
s0r[8:10] = np.radians(rg["theta0_deg"])
cases = {"regulacao": (hold_refs(way[0], p, dt, rg["horizon"]), s0r),
         "nominal": (trajectory_refs(traj_for(1.0), p, dt, settle), s0),
         "nominaltheta0": (trajectory_refs(traj_for(1.0), p, dt, settle), s0r),
         "estresse": (trajectory_refs(traj_for(lam_stress), p, dt, settle), s0)}

results, curves, macros, table = {}, {}, {}, []
for scen, (refs, x0) in cases.items():
    print(f"\n=== {scen} ===")
    for v in ["estados"] + list(observers):
        res = simulate(p, refs, x0, spec=spec, gains=gains, f_max=f_max, t_track=t_track,
                                    sched_rate=cc["schedule"]["rate_hz"],
                       observer=observers.get(v))
        m, e, pos = metrics(res, sc, settle)
        S = res["S"]
        Sh = res.get("Shat", S)
        est = Sh - S
        eth = DEG * np.abs(est[:, 8:10]).max(axis=1)
        above = np.where(eth > 0.1)[0]
        m["est_th"] = DEG * np.abs(est[:, 8:10]).max()
        m["est_thd"] = DEG * np.abs(est[:, 3:5]).max()
        m["est_v"] = 1000 * np.abs(est[:, 0:2]).max()
        m["t_est"] = float(res["t"][above[-1]]) if len(above) else 0.0
        for j, ax_ in enumerate("xy"):
            ej = DEG * np.abs(est[:, 8 + j])
            m[f"est_th{ax_}"] = ej.max()
            ab = np.where(ej > 0.1)[0]
            m[f"t_est{ax_}"] = float(res["t"][ab[-1]]) if len(ab) else 0.0
        m["t_acom"] = settling_time(res["t"], S[:, 5:], rg["settle_deg"])
        m["sat"] = 100 * float(np.mean(np.any(np.abs(res["U"] - res["F"]) > 1e-9, axis=1)))
        # theta0 maximo sem saturar x/y (pico da realimentacao escala com theta0; so regulacao)
        um = np.abs(res["U"][:, :2]).max(axis=0)
        m["th0_lim"] = rg["theta0_deg"] * float(np.min(f_max[:2] / um)) if scen == "regulacao" else 0.0
        key = f"obs_{scen}_{v}"
        results[key] = m
        curves[key] = (res, e, est)
        macros.update({f"{key}-{k}": val for k, val in m.items()})
        write_csv(key, {
            "t": res["t"], "x": S[:, 5], "y": S[:, 6], "l": S[:, 7],
            "thx": DEG * S[:, 8], "thy": DEG * S[:, 9],
            "thxh": DEG * Sh[:, 8], "thyh": DEG * Sh[:, 9],
            "ethx": DEG * est[:, 8], "ethy": DEG * est[:, 9],
            "xm": pos[:, 0], "ym": pos[:, 1], "xd": res["path"][:, 0], "yd": res["path"][:, 1],
            "ld": res["path"][:, 2],
            "ex": 1000 * e[:, 0], "ey": 1000 * e[:, 1], "el": 1000 * e[:, 2],
            "fx": res["F"][:, 0], "fy": res["F"][:, 1], "fl": res["F"][:, 2]},
            tag, sim["csv_points"])
        print(f"  {label(v):12s} max err = ({m['max_x']:5.1f},{m['max_y']:5.1f},{m['max_l']:5.1f}) mm"
              f"  RMSE = ({m['rmse_x']:5.1f},{m['rmse_y']:5.1f},{m['rmse_l']:5.1f}) mm"
              f"  th = ({m['max_thx']:4.1f},{m['max_thy']:4.1f})°  res = {m['residual']:.2f}°"
              f"  t_acom = {m['t_acom']:4.2f} s  est: th {m['est_th']:5.2f}° thd {m['est_thd']:6.1f}°/s"
              f" v {m['est_v']:6.1f} mm/s  t_est = {m['t_est']:4.2f} s"
              f"  F = ({m['fx']:4.0f},{m['fy']:4.0f},{m['fl']:4.0f}) N  sat {m['sat']:4.1f}%")
        table.append([scen, label(v)] + [m[k] for k in (
            "max_x", "max_y", "max_l", "max_thx", "max_thy", "t_acom", "est_th", "t_est",
            "fx", "fy", "fl", "sat", "th0_lim")])

write_table("observador_varredura",
            ["Caso", "Realim.", "máx $e_x$", "máx $e_y$", "máx $e_l$", r"máx $\theta_x$",
             r"máx $\theta_y$", r"$t_{acom}$", r"máx $|\tilde\theta|$", r"$t_{est}$",
             "$f_x$", "$f_y$", "$f_l$", r"sat. (\%)", r"$\theta_{0,\max}$"], table, tag)

# ------------------------------------------------- comparacao final
print(f"\n=== comparação final (alpha = {alpha:g}) ===")
refs, x0 = cases["regulacao"]
ma = simulate(p, refs, x0, mode="open", f_max=f_max)
ts_ma = settling_time(ma["t"], ma["S"][:, 5:], rg["settle_deg"])
write_csv("obs_regulacao_ma", {"t": ma["t"], "x": ma["S"][:, 5], "y": ma["S"][:, 6],
                               "thx": DEG * ma["S"][:, 8], "thy": DEG * ma["S"][:, 9]},
          tag, sim["csv_points"])
final = {"ma": {"t_acom": ts_ma, "max_thx": DEG * np.abs(ma["S"][:, 8]).max(),
                "max_thy": DEG * np.abs(ma["S"][:, 9]).max(), "fx": 0.0, "fy": 0.0}}
macros["obs-alpha"] = alpha
macros["obs_regulacao_ma-t_acom"] = ts_ma
# malha aberta na trajetoria = feedforward puro, com o mesmo balanco inicial desconhecido
refs, x0 = cases["nominaltheta0"]
ff = simulate(p, refs, x0, mode="ff", f_max=f_max)
m, e, pos = metrics(ff, sc, settle)
S = ff["S"]
write_csv("obs_nominaltheta0_ffpuro", {
    "t": ff["t"], "x": S[:, 5], "y": S[:, 6], "l": S[:, 7],
    "thx": DEG * S[:, 8], "thy": DEG * S[:, 9], "thxh": DEG * S[:, 8], "thyh": DEG * S[:, 9],
    "ethx": 0 * S[:, 8], "ethy": 0 * S[:, 9],
    "xm": pos[:, 0], "ym": pos[:, 1], "xd": ff["path"][:, 0], "yd": ff["path"][:, 1],
    "ld": ff["path"][:, 2], "ex": 1000 * e[:, 0], "ey": 1000 * e[:, 1], "el": 1000 * e[:, 2],
    "fx": ff["F"][:, 0], "fy": ff["F"][:, 1], "fl": ff["F"][:, 2]}, tag, sim["csv_points"])
results["obs_nominaltheta0_ffpuro"] = m
macros.update({f"obs_nominaltheta0_ffpuro-{k}": v for k, v in m.items()})

names = {"ffpuro": "FF puro", "estados": "Estados medidos",
         chosen: f"Observador ($\\alpha={alpha:g}$)"}
for v, lab in names.items():
    m = results[f"obs_nominaltheta0_{v}"]
    print(f"  nominal theta0 {lab:28s} RMSE = ({m['rmse_x']:.1f},{m['rmse_y']:.1f}) mm  "
          f"res = {m['residual']:.2f}°  F = ({m['fx']:.0f},{m['fy']:.0f}) N")
groups = []
for axis in "xy":
    rows = []
    for v, lab in names.items():
        m = results[f"obs_nominaltheta0_{v}"]
        obs = v == chosen
        rows.append([lab] + [fixed(m[k]) for k in (f"rmse_{axis}", f"max_{axis}",
                                                   f"max_th{axis}", f"res_{axis}")]
                    + ([fixed(m[f"est_th{axis}"]), fixed(m[f"t_est{axis}"])] if obs else ["--", "--"])
                    + [fixed(m[f"f{axis}"])])
    groups.append((f"${axis}$", rows))
write_grouped_table("observador_final",
                    ["Eixo", "Realimentação", "RMSE", r"máx $|e|$", r"máx $|\theta|$",
                     r"$\theta$ res.", r"máx $|\tilde\theta|$", r"$t_{est}$", r"máx $|f|$"],
                    groups, tag)

# polos do alpha escolhido, agrupados por eixo (a varredura fica em observador_ganhos)
groups = []
for axis in "xy":
    rows = []
    for l in (p.l_min, p.l0, p.l_max):
        pol = observer_poles(axis, p, l, zeta, wp, alpha)
        rows.append([l, pol[0].real,
                     f"${pol[1].real:.2f} \\pm {abs(pol[1].imag):.2f}j$".replace(".", "{,}"),
                     pol[3].real])
    groups.append((f"${axis}$", rows))
pol = observer_poles("l", p, p.l0, zeta, wp, alpha)
groups.append(("$l$", [["--", pol[0].real, "--", pol[1].real]]))
write_grouped_table("observador_polos", ["Eixo", "$l$ (m)", "polo real", "polos complexos",
                                         r"polo em $-\alpha\omega_p$"], groups, tag)
write_metric_macros("metricas_observador", macros, tag)

fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
ax[0].plot(ma["t"], DEG * ma["S"][:, 8], "C0", lw=1, label="malha aberta")
for v, lab, c in (("estados", "MF, estados", "C1"),
                  (chosen, f"MF, observador (alpha = {alpha:g})", "C2")):
    res, e, est = curves[f"obs_regulacao_{v}"]
    ax[0].plot(res["t"], DEG * res["S"][:, 8], c, lw=1, label=lab)
    ax[1].plot(res["t"], DEG * est[:, 8], c, lw=1, label=lab)
    ax[2].plot(res["t"], res["F"][:, 0], c, lw=1, label=lab)
for a in ax[:2]:
    a.axhline(0, color="k", ls=":", lw=1)
for sgn in (-1, 1):
    ax[2].axhline(sgn * f_max[0], color="r", ls="--", lw=0.8)
ax[0].set_ylabel("th_x [deg]")
ax[1].set_ylabel("th_x est. - real [deg]")
ax[2].set_ylabel("fx [N]")
ax[0].legend(fontsize=8)
ax[2].set_xlabel("t [s]")
ax[0].set_xlim(0, 6)
fig.tight_layout()
fig.savefig(out_path("figs", "observador_final_regulacao.png"), dpi=110)
plt.close(fig)

# --------------------------------------------------------------- figuras
for scen in cases:
    fig, ax = plt.subplots(4, 2, figsize=(12, 10), sharex=True)
    for key, (res, e, est) in curves.items():
        if key.split("_")[1] != scen:
            continue
        t, S, lab = res["t"], res["S"], label(key.split("_")[2])
        ls = "k--" if lab == "estados" else "-"
        for j in range(2):
            ax[0, j].plot(t, 1000 * e[:, j], ls, lw=1, label=lab)
            ax[1, j].plot(t, DEG * S[:, 8 + j], ls, lw=1, label=lab)
            ax[2, j].plot(t, DEG * est[:, 8 + j], ls, lw=1, label=lab)
            ax[3, j].plot(t, res["F"][:, j], ls, lw=1, label=lab)
    for j, c in enumerate("xy"):
        ax[0, j].set_ylabel(f"erro {c} carga [mm]")
        ax[1, j].set_ylabel(f"th_{c} [deg]")
        ax[2, j].set_ylabel(f"th_{c} est. - real [deg]")
        ax[3, j].set_ylabel(f"f{c} [N]")
        for sgn in (-1, 1):
            ax[3, j].axhline(sgn * f_max[j], color="r", ls="--", lw=0.8)
        ax[-1, j].set_xlabel("t [s]")
    ax[0, 0].legend(fontsize=8)
    fig.suptitle(f"observador - {scen}")
    if scen == "regulacao":
        for a in ax.flat:
            a.set_xlim(0, 4)
    elif scen == "nominaltheta0":
        for a in ax[2]:
            a.set_xlim(0, 2)
    fig.tight_layout()
    fig.savefig(out_path("figs", f"observador_{scen}.png"), dpi=110)
    plt.close(fig)
