"""Realimentacao de estados (B, C, D) com K(l) agendado, aplicada ao modelo NL.

B: u = -K x + ki xa;  C: B + feedforward e referencia de estados;
D: integrador duplo (sem feedforward).  Estados medidos (sem observador ainda).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane.config import config_hash, load, load_plant
from crane.control import (DEG, SPECS, Gains, desired_poles, hold_refs, lag_time, metrics,
                           ramp_error, settling_time, simulate, trajectory_refs)
from crane.export import out_path, write_csv, write_metric_macros, write_table
from crane.planner import plan
from crane.trajectory import Trajectory, durations

p = load_plant()
sc = load("scenario")
tc = load("trajectory", ("limits", "timing", "trapezoid_beta", "stress"))
sim = load("sim")
cc = load("control", ("poles", "schedule", "requirements", "regulation"))
tag = config_hash("plant", "scenario", "trajectory", "sim", "control")
zeta, wp, req = cc["poles"]["zeta"], cc["poles"]["omega_p"], cc["requirements"]
dt, settle = sim["dt"], sim["settle_after_stop"]

way = plan(sc, p.l_min, p.l_max)
T = durations(way, p, tc)
traj_for = lambda lam: Trajectory(way, T * lam, "poly7", tc["trapezoid_beta"])
gains = {n: Gains(p, zeta, wp, s.n_int, cc["schedule"]["points"]) for n, s in SPECS.items()}


def tex(z: complex) -> str:
    re = f"{z.real:.2f}".replace(".", "{,}")
    if abs(z.imag) < 1e-9:
        return f"${re}$"
    im = f"{abs(z.imag):.2f}".replace(".", "{,}")
    return f"${re} \\pm {im}j$"


# ------------------------------------------------------------------ polos
rows = []
for axis, lengths in (("x", (p.l_min, p.l0, p.l_max)), ("y", (p.l_min, p.l0, p.l_max)),
                      ("l", (p.l0,))):
    for l in lengths:
        pol = desired_poles(axis, p, l, zeta, wp, 1)
        pair = tex(pol[1]) if axis != "l" else "--"
        rows.append([f"${axis}$", "--" if axis == "l" else f"{l:.2f}".replace(".", "{,}"),
                     tex(pol[0]), pair, tex(-wp)])
write_table("controle_polos", ["Eixo", "$l$ (m)", "atrito", "par pendular",
                               "posição/integrador"], rows, tag)

# --------------------------------------------------- erro constante em rampa
print("\nerro constante em rampa (LTI fechado, l = l0)   requisito:",
      f"<= {req['ramp_error_mm']} mm")
rows = []
for axis, v in (("x", req["ramp_speed_xy"]), ("y", req["ramp_speed_xy"]),
                ("l", req["ramp_speed_l"])):
    tau = lag_time(desired_poles(axis, p, p.l0, zeta, wp, 1))
    eB = 1000 * ramp_error(SPECS["B"], axis, p, p.l0, zeta, wp, v)
    eD = 1000 * ramp_error(SPECS["D"], axis, p, p.l0, zeta, wp, v)
    ok = lambda e: "sim" if abs(e) <= req["ramp_error_mm"] else "não"
    print(f"  {axis}: v = {v} m/s  tau = {tau:.3f} s  B: {eB:.1f} mm ({ok(eB)})  "
          f"D: {eD:.3f} mm ({ok(eD)})")
    rows.append([f"${axis}$", f"${v:.2f}$".replace(".", "{,}"), tau, eB, ok(eB), eD, ok(eD)])
write_table("controle_rampa", ["Eixo", "$v$ (m/s)", r"$\tau$ (s)", "B (mm)", "atende",
                               "D (mm)", "atende"], rows, tag)

# ------------------------------------------------------------ trajetoria
traj1 = traj_for(1.0)
acc = traj1.sample(np.linspace(0, traj1.total, 4000))[:, 2, :2]
lam_stress = float(np.sqrt(DEG * np.abs(acc).max() / p.g / tc["stress"]["target_theta_deg"]))
print(f"\nlambda de estresse = {lam_stress:.3f}")

s0 = np.zeros(10)
s0[5:8] = way[0]
results, curves, macros = {}, {}, {}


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
    S, F = res["S"], res["F"]
    write_csv(key, {
        "t": res["t"], "x": S[:, 5], "y": S[:, 6], "l": S[:, 7],
        "thx": DEG * S[:, 8], "thy": DEG * S[:, 9],
        "xm": pos[:, 0], "ym": pos[:, 1], "zm": pos[:, 2],
        "xd": res["path"][:, 0], "yd": res["path"][:, 1], "ld": res["path"][:, 2],
        "ex": 1000 * e[:, 0], "ey": 1000 * e[:, 1], "el": 1000 * e[:, 2],
        "fx": F[:, 0], "fy": F[:, 1], "fl": F[:, 2]}, tag, sim["csv_points"])
    print(f"  {name:6s} RMSE(x,y,l) = ({m['rmse_x']:6.1f},{m['rmse_y']:6.1f},{m['rmse_l']:6.1f}) mm"
          f"  max err = ({m['max_x']:5.0f},{m['max_y']:5.0f},{m['max_l']:4.0f}) mm"
          f"  th = ({m['max_thx']:4.1f},{m['max_thy']:4.1f})°  res = {m['residual']:.2f}°"
          f"  F = ({m['fx']:5.0f},{m['fy']:5.0f},{m['fl']:5.0f}) N  [th/erro: {check(m)}]")


for scen, lam in (("nominal", 1.0), ("estresse", lam_stress)):
    print(f"\n=== trajetória, cenário {scen} (T total = {traj_for(lam).total:.1f} s) ===")
    refs = trajectory_refs(traj_for(lam), p, dt, settle)
    record(scen, "ffpuro", simulate(p, refs, s0, mode="ff"))
    for name, spec in SPECS.items():
        record(scen, name, simulate(p, refs, s0, spec=spec, gains=gains[name]))

# -------------------------------------------------------------- regulacao
rg = cc["regulation"]
print(f"\n=== regulação: theta0 = {rg['theta0_deg']}° (x e y), referência parada ===")
refs = hold_refs(way[0], p, dt, rg["horizon"])
s0r = s0.copy()
s0r[8:10] = np.radians(rg["theta0_deg"])
reg = {}
for name, kw in (("ma", dict(mode="open")),
                 ("B", dict(spec=SPECS["B"], gains=gains["B"])),
                 ("D", dict(spec=SPECS["D"], gains=gains["D"]))):
    res = simulate(p, refs, s0r, **kw)
    ts = settling_time(res["t"], res["S"][:, 5:], rg["settle_deg"])
    reg[name] = res
    macros[f"ctrl_regulacao_{name}-t_acom"] = ts
    macros[f"ctrl_regulacao_{name}-fx"] = np.abs(res["F"][:, 0]).max()
    macros[f"ctrl_regulacao_{name}-fy"] = np.abs(res["F"][:, 1]).max()
    S = res["S"]
    write_csv(f"ctrl_regulacao_{name}", {"t": res["t"], "x": S[:, 5], "y": S[:, 6],
              "thx": DEG * S[:, 8], "thy": DEG * S[:, 9], "fx": res["F"][:, 0],
              "fy": res["F"][:, 1]}, tag, sim["csv_points"])
    print(f"  {name:3s} acomoda |th| < {rg['settle_deg']}° em {ts:5.1f} s"
          f"   F = ({np.abs(res['F'][:, 0]).max():.0f}, {np.abs(res['F'][:, 1]).max():.0f}) N")

write_metric_macros("metricas_controle", macros, tag)
keys = ["rmse_x", "rmse_y", "rmse_l", "max_x", "max_y", "max_l", "max_thx", "max_thy",
        "residual", "fx", "fy", "fl"]
write_table("controle_metricas",
            ["Caso", "RMSE $x$", "RMSE $y$", "RMSE $l$", "máx $e_x$", "máx $e_y$", "máx $e_l$",
             r"máx $\theta_x$", r"máx $\theta_y$", r"$\theta$ res.", "$f_x$", "$f_y$", "$f_l$"],
            [[k.replace("ctrl_", "").replace("_", r"\_")] + [m[x] for x in keys]
             for k, m in results.items()], tag)

# --------------------------------------------------------------- figuras
for scen in ("nominal", "estresse"):
    fig, ax = plt.subplots(4, 2, figsize=(12, 10), sharex=True)
    keys_s = [k for k in curves if f"_{scen}_" in k]
    for key in keys_s:
        res, e, pos = curves[key]
        t, q, lab = res["t"], res["S"][:, 5:], key.split("_")[-1]
        for i, data in enumerate((pos[:, 0], pos[:, 1], q[:, 2])):
            ax[i, 0].plot(t, data, lw=1, label=lab)
            ax[i, 1].plot(t, 1000 * e[:, i], lw=1, label=lab)
        ax[3, 0].plot(t, DEG * q[:, 3], lw=1, label=lab)
        ax[3, 1].plot(t, DEG * q[:, 4], lw=1, label=lab)
    res = curves[keys_s[-1]][0]
    t, path = res["t"], res["path"]
    for i in range(3):
        ax[i, 0].plot(t, path[:, i], "k:", lw=1.2, label="referência")
        ax[i, 1].axhline(0, color="k", ls=":", lw=1)
    for a in ax[3]:
        a.axhline(0, color="k", ls=":", lw=1)
    for a, lab in zip(ax.flat, ("x carga [m]", "erro x carga [mm]", "y carga [m]",
                                "erro y carga [mm]", "l [m]", "erro l [mm]",
                                "th_x [deg]", "th_y [deg]")):
        a.set_ylabel(lab)
    ax[0, 0].legend(ncol=3, fontsize=8)
    fig.suptitle(scen)
    for a in ax[-1]:
        a.set_xlabel("t [s]")
    fig.tight_layout()
    fig.savefig(out_path("figs", f"controle_{scen}.png"), dpi=110)
    plt.close(fig)

fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
for name, res in reg.items():
    ax[0].plot(res["t"], res["S"][:, 5], lw=1, label=name)
    ax[1].plot(res["t"], DEG * res["S"][:, 8], lw=1, label=name)
    ax[2].plot(res["t"], res["F"][:, 0], lw=1, label=name)
ax[0].plot(res["t"], res["path"][:, 0], "k:", lw=1.2, label="referência")
ax[1].axhline(0, color="k", ls=":", lw=1)
ax[0].set_ylabel("x carro [m]")
ax[1].set_ylabel("th_x [deg]")
ax[2].set_ylabel("fx [N]")
ax[0].legend()
ax[2].set_xlabel("t [s]")
fig.tight_layout()
fig.savefig(out_path("figs", "controle_regulacao.png"), dpi=110)
plt.close(fig)
