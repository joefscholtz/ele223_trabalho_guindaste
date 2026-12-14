"""Uso: python3 LaTex/presentation/figs/gerar_slides.py. Versoes 16:9 das figuras de
trajetoria do artigo (paineis em linhas: posicao, erro, angulo, esforco; legenda no topo)."""
from pathlib import Path

FIGS = Path(__file__).resolve().parent
PANEL = {
    "x": ("xm", r"$x_m$ (m)", "xd", None), "y": ("ym", r"$y_m$ (m)", "yd", None),
    "l": ("l", r"$l$ (m)", "ld", None),
    "ex": ("ex", r"$e_x$ (mm)", None, None), "ey": ("ey", r"$e_y$ (mm)", None, None),
    "el": ("el", r"$e_l$ (mm)", None, None),
    "thx": ("thx", r"$\theta_x$ ($^\circ$)", None, None), "thy": ("thy", r"$\theta_y$ ($^\circ$)", None, None),
    "fx": ("fx", r"$f_x$ (N)", None, r"\fmaxx"), "fy": ("fy", r"$f_y$ (N)", None, r"\fmaxy"),
    "fl": ("fl", r"$f_l$ (N)", None, r"\fmaxl"),
}


def figure(name, cases, layout, tend, width, height, leg_col, leg_x=0.5):
    rows, cols = len(layout), len(layout[0])
    bottom = {c: max(r for r in range(rows) if layout[r][c]) for c in range(cols)}
    out = [f"% Gerado por gerar_slides.py: {name}", r"\begin{tikzpicture}", r"\begin{groupplot}[res,",
           f"    group style={{group size={cols} by {rows}, horizontal sep=1.35cm, vertical sep=0.15cm}}, scale only axis,",
           f"    width={width}, height={height}, xmin=0, xmax={tend}, max space between ticks=12, xtick distance=5,",
           r"    tick label style={font=\tiny}, label style={font=\scriptsize},",
           r"    ylabel style={yshift=-3pt}, xlabel style={yshift=2pt}]"]
    for r, line in enumerate(layout):
        for c, key in enumerate(line):
            if key is None:
                out.append(r"  \nextgroupplot[group/empty plot]")
                continue
            col, ylabel, ref, sat = PANEL[key]
            opts = [f"ylabel={{{ylabel}}}",
                    r"xlabel={$t$ (s)}" if r == bottom[c] else "xticklabels={}"]
            leg = (r, c) == (0, leg_col)
            if leg:
                opts.append(r"legend columns=-1, legend style={at={(" + str(leg_x) + r",1.06)}, anchor=south, "
                            r"font=\scriptsize, draw=none, /tikz/every even column/.append style={column sep=6pt}}")
            out.append(r"  \nextgroupplot[" + ", ".join(opts) + "]")
            for style, csv, _ in cases:
                out.append(rf"  \addplot[{style}] table[x=t, y={col}] {{\csvd{{{csv}}}}};")
            if ref:
                out.append(rf"  \addplot[ref] table[x=t, y={ref}] {{\csvd{{{cases[0][1]}}}}};")
            elif leg:
                out.append(r"  \addlegendimage{ref}")
            if sat:
                out.append(rf"  \satline{{{sat}}}{{{tend}}}{{red!70!black}}")
            if leg:
                labels = [lab if "," not in lab else "{" + lab + "}" for *_, lab in cases]
                out.append(r"  \legend{" + ", ".join(labels + ["referência"]) + "}")
    out += [r"\end{groupplot}", r"\end{tikzpicture}", ""]
    (FIGS / f"{name}.tex").write_text("\n".join(out), encoding="utf-8")


figure("nominal_slide",
       [("int", "ctrl_nominal_int", "Integral"), ("int2", "ctrl_nominal_int2", "Integral dupla"),
        ("ffint", "ctrl_nominal_ffint", "FF + integral"), ("ffpuro", "ctrl_nominal_ffpuro", "FF puro")],
       [("x", "y", "l"), ("ex", "ey", "el"), ("thx", "thy", None), ("fx", "fy", "fl")],
       r"\tnominal", "3.55cm", "1.25cm", 1)
figure("observador_slide",
       [("ffpuro", "obs_nominaltheta0_ffpuro", "FF puro"),
        ("mfest", "obs_nominaltheta0_estados", "MF, estados medidos"),
        ("mfobs", "obs_nominaltheta0_a3", r"MF, observador ($\alpha=3$)")],
       [("x", "y"), ("ex", "ey"), ("thx", "thy"), ("fx", "fy")],
       r"\tnominal", "5.6cm", "1.25cm", 0, 1.13)
