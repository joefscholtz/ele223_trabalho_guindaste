"""Realimentacao de estados com K(l) agendado, aplicada ao modelo NL.

int:   integral,        u = -K x + ki xa
ffint: FF + integral,   int + feedforward e referencia de estados
int2:  integral dupla,  sem feedforward
Estados medidos (sem observador ainda). A planta recebe sat(u), com anti-windup por
back-calculation. Estresse: T -> lambda T ate max|u_ff| = ff_fraction * sat.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane.config import config_hash, force_limits, load, load_plant
from crane.control import (DEG, LABELS, SPECS, Gains, desired_poles, ff_peak, hold_refs, lag_time,
                           metrics, ramp_error, settling_time, simulate, stress_lambda,
                           trajectory_refs)
from crane.export import fixed, write_grouped_table, out_path, write_csv, write_metric_macros, write_table
from crane.planner import plan
from crane.trajectory import Trajectory, durations

p = load_plant()
sc = load("scenario")
tc = load("trajectory", ("limits", "timing", "trapezoid_beta", "stress"))
sim = load("sim")
cc = load("control", ("poles", "schedule", "requirements", "regulation",
                      "antiwindup", "stress"))
tag = config_hash("plant", "scenario", "trajectory", "sim", "control")
zeta, wp, req = cc["poles"]["zeta"], cc["poles"]["omega_p"], cc["requirements"]
dt, settle = sim["dt"], sim["settle_after_stop"]
f_max = force_limits()
t_track = cc["antiwindup"]["t_track"]

way = plan(sc, p.l_min, p.l_max)
T = durations(way, p, tc, force_limits())
traj_for = lambda lam: Trajectory(way, T * lam, "poly7", tc["trapezoid_beta"])
gains = {n: Gains(p, zeta, wp, s.n_int, cc["schedule"]["points"]) for n, s in SPECS.items()}


def tex(z: complex) -> str:
    re = f"{z.real:.2f}".replace(".", "{,}")
    if abs(z.imag) < 1e-9:
        return f"${re}$"
    im = f"{abs(z.imag):.2f}".replace(".", "{,}")
    return f"${re} \\pm {im}j$"


# ------------------------------------------------------------------ polos
groups = []
for axis, lengths in (("x", (p.l_min, p.l0, p.l_max)), ("y", (p.l_min, p.l0, p.l_max)),
                      ("l", (p.l0,))):
    rows = []
    for l in lengths:
        pol = desired_poles(axis, p, l, zeta, wp, 1)
        pair = tex(pol[1]) if axis != "l" else "--"
        rows.append(["--" if axis == "l" else f"{l:.2f}".replace(".", "{,}"),
                     tex(pol[0]), pair, tex(-wp)])
    groups.append((f"${axis}$", rows))
write_grouped_table("controle_polos", ["Eixo", "$l$ (m)", "polo real", "polos complexos",
                                       r"polo múltiplo em $-\omega_p$"], groups, tag)

# --------------------------------------------------- erro constante em rampa
print("\nerro constante em rampa (LTI fechado, l = l0)   requisito:",
      f"<= {req['ramp_error_mm']} mm")
rows = []
for axis, v in (("x", req["ramp_speed_xy"]), ("y", req["ramp_speed_xy"]),
                ("l", req["ramp_speed_l"])):
    tau = lag_time(desired_poles(axis, p, p.l0, zeta, wp, 1))
    eB = 1000 * ramp_error(SPECS["int"], axis, p, p.l0, zeta, wp, v)
    eD = 1000 * ramp_error(SPECS["int2"], axis, p, p.l0, zeta, wp, v)
    ok = lambda e: "sim" if abs(e) <= req["ramp_error_mm"] else "não"
    print(f"  {axis}: v = {v} m/s  tau = {tau:.3f} s  integral: {eB:.1f} mm ({ok(eB)})  "
          f"integral dupla: {eD:.3f} mm ({ok(eD)})")
    rows.append([f"${axis}$", f"${v:.2f}$".replace(".", "{,}"), tau, eB, ok(eB), eD, ok(eD)])
write_table("controle_rampa", ["Eixo", "$v$ (m/s)", r"$\tau$ (s)", "Integral (mm)", "atende",
                               "Integral dupla (mm)", "atende"], rows, tag)

# ------------------------------------------------------------ trajetoria
sch = cc["schedule"]
macros = {"ctrl-sched_pontos": sch["points"], "ctrl-sched_rate": sch["rate_hz"],
          "ctrl-sched_dl": 1000 * (p.l_max - p.l_min) / (sch["points"] - 1)}
print(f"\nagendamento: {sch['points']} pontos em l (dl = {macros['ctrl-sched_dl']:.1f} mm),"
      f" interpolacao linear, l amostrado a {sch['rate_hz']:g} Hz")
lam_stress = stress_lambda(traj_for, p, f_max, cc["stress"]["ff_fraction"])
tr = traj_for(lam_stress)
acc = tr.sample(np.linspace(0, tr.total, 4000))[:, 2, :2]
print(f"\nlambda de estresse = {lam_stress:.3f}: theta_ref = {DEG * np.abs(acc).max() / p.g:.2f}°,"
      f" max|u_ff| = {ff_peak(tr, p).round()} N")
macros["ctrl-lambda_estresse"] = lam_stress

s0 = np.zeros(10)
s0[5:8] = way[0]
results, curves = {}, {}


def check(m):
    th = max(m["max_thx"], m["max_thy"]) <= req["theta_max_deg"]
    er = max(m["max_x"], m["max_y"], m["max_l"]) <= req["load_error_mm"]
    return ("ok" if th else "NÃO") + "/" + ("ok" if er else "NÃO")


def record(scen, name, res):
    m, e, pos = metrics(res, sc, settle)
    key = f"ctrl_{scen}_{name}"
    results[key] = m
    curves[key] = (res, e, pos)
    macros.update({f"{key}-{k}": v for k, v in m.items()})
    S, F, U = res["S"], res["F"], res["U"]
    m["sat"] = 100 * float(np.mean(np.any(np.abs(U - F) > 1e-9, axis=1)))
    for j, ax_ in enumerate("xyl"):
        m[f"sat_{ax_}"] = 100 * float(np.mean(np.abs(U[:, j] - F[:, j]) > 1e-9))
    macros.update({f"{key}-{k}": m[k] for k in ("sat", "sat_x", "sat_y", "sat_l")})
    write_csv(key, {
        "t": res["t"], "x": S[:, 5], "y": S[:, 6], "l": S[:, 7],
        "thx": DEG * S[:, 8], "thy": DEG * S[:, 9],
        "xm": pos[:, 0], "ym": pos[:, 1], "zm": pos[:, 2],
        "xd": res["path"][:, 0], "yd": res["path"][:, 1], "ld": res["path"][:, 2],
        "ex": 1000 * e[:, 0], "ey": 1000 * e[:, 1], "el": 1000 * e[:, 2],
        "fx": F[:, 0], "fy": F[:, 1], "fl": F[:, 2],
        "ux": U[:, 0], "uy": U[:, 1], "ul": U[:, 2]}, tag, sim["csv_points"])
    print(f"  {LABELS[name]:15s} RMSE(x,y,l) = ({m['rmse_x']:6.1f},{m['rmse_y']:6.1f},{m['rmse_l']:6.1f}) mm"
          f"  max err = ({m['max_x']:5.0f},{m['max_y']:5.0f},{m['max_l']:4.0f}) mm"
          f"  th = ({m['max_thx']:4.1f},{m['max_thy']:4.1f})°  res = {m['residual']:.2f}°"
          f"  F = ({m['fx']:5.0f},{m['fy']:5.0f},{m['fl']:5.0f}) N  sat {m['sat']:4.1f}%"
          f"  [th/erro: {check(m)}]")


for scen, lam in (("nominal", 1.0), ("estresse", lam_stress)):
    print(f"\n=== trajetória, cenário {scen} (T total = {traj_for(lam).total:.1f} s) ===")
    refs = trajectory_refs(traj_for(lam), p, dt, settle)
    record(scen, "ffpuro", simulate(p, refs, s0, mode="ff", f_max=f_max))
    for name, spec in SPECS.items():
        record(scen, name, simulate(p, refs, s0, spec=spec, gains=gains[name], f_max=f_max,
                                    t_track=t_track,
                                    sched_rate=cc["schedule"]["rate_hz"]))

# -------------------------------------------------------------- regulacao
rg = cc["regulation"]
print(f"\n=== regulação: theta0 = {rg['theta0_deg']}° (x e y), referência parada ===")
refs = hold_refs(way[0], p, dt, rg["horizon"])
s0r = s0.copy()
s0r[8:10] = np.radians(rg["theta0_deg"])
reg = {}
for name, kw in (("ma", dict(mode="open")),
                 ("int", dict(spec=SPECS["int"], gains=gains["int"])),
                 ("int2", dict(spec=SPECS["int2"], gains=gains["int2"]))):
    res = simulate(p, refs, s0r, f_max=f_max, t_track=t_track,
                   sched_rate=cc["schedule"]["rate_hz"], **kw)
    ts = settling_time(res["t"], res["S"][:, 5:], rg["settle_deg"])
    reg[name] = res
    macros[f"ctrl_regulacao_{name}-t_acom"] = ts
    macros[f"ctrl_regulacao_{name}-fx"] = np.abs(res["F"][:, 0]).max()
    macros[f"ctrl_regulacao_{name}-fy"] = np.abs(res["F"][:, 1]).max()
    S = res["S"]
    write_csv(f"ctrl_regulacao_{name}", {"t": res["t"], "x": S[:, 5], "y": S[:, 6],
              "thx": DEG * S[:, 8], "thy": DEG * S[:, 9], "fx": res["F"][:, 0],
              "fy": res["F"][:, 1]}, tag, sim["csv_points"])
    print(f"  {LABELS[name]:15s} acomoda |th| < {rg['settle_deg']}° em {ts:5.1f} s"
          f"   F = ({np.abs(res['F'][:, 0]).max():.0f}, {np.abs(res['F'][:, 1]).max():.0f}) N")

write_metric_macros("metricas_controle", macros, tag)
# numeros crus para os eixos e as linhas de saturacao das figuras (PGFPlots)
t_end = {sc_: curves[f"ctrl_{sc_}_ffint"][0]["t"][-1] for sc_ in ("nominal", "estresse")}
out_path("tex", "limites.tex").write_text("\n".join([
    f"% config: {tag}",
    rf"\def\fmaxx{{{f_max[0]:.1f}}}", rf"\def\fmaxy{{{f_max[1]:.1f}}}",
    rf"\def\fmaxl{{{f_max[2]:.1f}}}", rf"\def\tnominal{{{t_end['nominal']:.2f}}}",
    rf"\def\testresse{{{t_end['estresse']:.2f}}}"]) + "\n", encoding="utf-8")
# metricas separadas por eixo, agrupadas por cenario
scen_label = {"nominal": "Nominal", "estresse": "Estresse"}
for axis in "xyl":
    keys = [f"rmse_{axis}", f"max_{axis}"] + ([f"max_th{axis}", f"res_{axis}"] if axis != "l" else []) \
        + [f"f{axis}"]
    header = ["Cenário", "Controlador", "RMSE", r"máx $|e|$"] \
        + ([r"máx $|\theta|$", r"$\theta$ res."] if axis != "l" else []) + [r"máx $|f|$"]
    groups = []
    for scen in ("nominal", "estresse"):
        groups.append((scen_label[scen], [[LABELS[k.split("_")[2]]] + [fixed(m[x]) for x in keys]
                                          for k, m in results.items() if k.split("_")[1] == scen]))
    write_grouped_table(f"controle_metricas_{axis}", header, groups, tag)

# --------------------------------------------------------------- figuras
for scen in ("nominal", "estresse"):
    fig, ax = plt.subplots(4, 3, figsize=(15, 10), sharex=True)
    keys_s = [k for k in curves if k.split("_")[1] == scen]
    for key in keys_s:
        res, e, pos = curves[key]
        t, q, lab = res["t"], res["S"][:, 5:], LABELS[key.split("_")[-1]]
        # FF puro coincide com o FF + integral quando nao ha erro: tracejado e por cima
        st = dict(lw=1.6, ls=(0, (5, 3)), zorder=3) if "ffpuro" in key else dict(lw=1)
        for j, data in enumerate((pos[:, 0], pos[:, 1], q[:, 2])):
            ax[0, j].plot(t, data, label=lab, **st)
            ax[1, j].plot(t, 1000 * e[:, j], label=lab, **st)
            ax[3, j].plot(t, res["F"][:, j], label=lab, **st)
        ax[2, 0].plot(t, DEG * q[:, 3], label=lab, **st)
        ax[2, 1].plot(t, DEG * q[:, 4], label=lab, **st)
    res = curves[keys_s[-1]][0]
    t, path = res["t"], res["path"]
    for j in range(3):
        ax[0, j].plot(t, path[:, j], "k:", lw=1.2, label="referência", zorder=4)
        ax[1, j].axhline(0, color="k", ls=":", lw=1)
        for sgn in (-1, 1):
            ax[3, j].axhline(sgn * f_max[j], color="r", ls="--", lw=0.8)
    for a in ax[2, :2]:
        a.axhline(0, color="k", ls=":", lw=1)
    ax[2, 2].axis("off")
    for j, axn in enumerate(("x carga", "y carga", "l")):
        ax[0, j].set_ylabel(f"{axn} [m]")
        ax[1, j].set_ylabel(f"erro {axn} [mm]")
        ax[3, j].set_ylabel(f"f{'xyl'[j]} [N]")
    ax[2, 0].set_ylabel("th_x [deg]")
    ax[2, 1].set_ylabel("th_y [deg]")
    ax[0, 0].legend(fontsize=8)
    fig.suptitle(scen)
    for a in ax[-1]:
        a.set_xlabel("t [s]")
    fig.tight_layout()
    fig.savefig(out_path("figs", f"controle_{scen}.png"), dpi=110)
    plt.close(fig)

fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
for name, res in reg.items():
    ax[0].plot(res["t"], res["S"][:, 5], lw=1, label=LABELS[name])
    ax[1].plot(res["t"], DEG * res["S"][:, 8], lw=1, label=LABELS[name])
    ax[2].plot(res["t"], res["F"][:, 0], lw=1, label=LABELS[name])
ax[0].plot(res["t"], res["path"][:, 0], "k:", lw=1.2, label="referência")
ax[1].axhline(0, color="k", ls=":", lw=1)
for sgn in (-1, 1):
    ax[2].axhline(sgn * f_max[0], color="r", ls="--", lw=0.8)
ax[0].set_ylabel("x carro [m]")
ax[1].set_ylabel("th_x [deg]")
ax[2].set_ylabel("fx [N]")
ax[0].legend()
ax[2].set_xlabel("t [s]")
fig.tight_layout()
fig.savefig(out_path("figs", "controle_regulacao.png"), dpi=110)
plt.close(fig)
