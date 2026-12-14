"""Uso: python3 LaTex/figs/gerar_figuras.py. Gera figs/controle_{nominal,estresse}.tex e figs/observador_nominal.tex (uma coluna,
legenda unica abaixo da figura)."""
from pathlib import Path

FIGS = Path(__file__).resolve().parent

# (estilo, arquivo csv, rotulo da legenda)
CTRL = lambda sc: [("int", f"ctrl_{sc}_int", "Integral"),
                   ("int2", f"ctrl_{sc}_int2", "Integral dupla"),
                   ("ffint", f"ctrl_{sc}_ffint", "FF + integral")]
OBS = [("ffpuro", "obs_nominaltheta0_ffpuro", "FF puro"),
       ("mfest", "obs_nominaltheta0_estados", "MF, estados medidos"),
       ("mfobs", "obs_nominaltheta0_a3", r"MF, observador ($\alpha=3$)")]

PANEL = {  # coluna y, rotulo, referencia, saturacao
    "x": ("xm", r"$x$ da carga (m)", "xd", None),
    "y": ("ym", r"$y$ da carga (m)", "yd", None),
    "l": ("l", r"$l$ (m)", "ld", None),
    "ex": ("ex", r"$e_x$ (mm)", None, None),
    "ey": ("ey", r"$e_y$ (mm)", None, None),
    "el": ("el", r"$e_l$ (mm)", None, None),
    "thx": ("thx", r"$\theta_x$ ($^\circ$)", None, None),
    "thy": ("thy", r"$\theta_y$ ($^\circ$)", None, None),
    "fx": ("fx", r"$f_x$ (N)", None, r"\fmaxx"),
    "fy": ("fy", r"$f_y$ (N)", None, r"\fmaxy"),
    "fl": ("fl", r"$f_l$ (N)", None, r"\fmaxl"),
}


def figure(name, header, cases, layout, tend, legend_cols):
    """layout: lista de linhas, cada uma com 2 paineis (None = vazio)."""
    rows = len(layout)
    # paineis que levam rotulos do eixo t: o ultimo nao vazio de cada coluna
    bottom = {c: max(r for r in range(rows) if layout[r][c]) for c in range(2)}
    out = [header, r"\begin{tikzpicture}", r"\begin{groupplot}[res,",
           f"    group style={{group size=2 by {rows}, horizontal sep=1.45cm, vertical sep=0.22cm}},",
           f"    width=0.555\\linewidth, height=2.75cm, max space between ticks=14, xmin=0, xmax={tend},",
           r"    ylabel style={font=\scriptsize, yshift=-2pt}]"]
    # legenda unica: no ultimo painel da coluna 1, centralizada sob as duas colunas
    leg_at = (bottom[0], 0)
    for r, line in enumerate(layout):
        for c, key in enumerate(line):
            if key is None:
                out.append(r"  \nextgroupplot[group/empty plot]")
                continue
            col, ylabel, ref, sat = PANEL[key]
            opts = [f"ylabel={{{ylabel}}}"]
            opts.append(r"xlabel={$t$ (s)}" if r == bottom[c] else "xticklabels={}")
            if (r, c) == leg_at:
                opts.append(f"legend columns={legend_cols}, legend style={{at={{(1.2,0)}}, "
                            "anchor=north, yshift=-0.85cm, font=\\scriptsize}")
            out.append(r"  \nextgroupplot[" + ", ".join(opts) + "]")
            for style, csv, _ in cases:
                out.append(rf"  \addplot[{style}] table[x=t, y={col}] {{\csvd{{{csv}}}}};")
            if ref:
                out.append(rf"  \addplot[ref] table[x=t, y={ref}] {{\csvd{{{cases[0][1]}}}}};")
            if sat:
                out.append(rf"  \satline{{{sat}}}{{{tend}}}{{red!70!black}}")
            if (r, c) == leg_at:
                if not ref:
                    out.append(r"  \addlegendimage{ref}")
                labels = [lab if "," not in lab else "{" + lab + "}" for *_, lab in cases]
                out.append(r"  \legend{" + ", ".join(labels + ["referência"]) + "}")
    out += [r"\end{groupplot}",
            r"\end{tikzpicture}", ""]
    (FIGS / f"{name}.tex").write_text("\n".join(out), encoding="utf-8")


LAYOUT3 = [("x", "y"), ("ex", "ey"), ("thx", "thy"), ("fx", "fy"), ("l", "el"), ("fl", None)]
for sc, tend, extra in (("nominal", r"\tnominal",
                         [("ffpuro", "ctrl_nominal_ffpuro", "FF puro")]),
                        ("estresse", r"\testresse", [])):
    figure(f"controle_{sc}",
           f"% Trajetoria {sc}: posicao da carga e referencia, erro, angulo e esforco aplicado\n"
           "% (limites dos atuadores tracejados). Gerado por gerar_figuras.py; dados: 05_controle.py.",
           CTRL(sc) + extra, LAYOUT3, tend, 3)
figure("observador_nominal",
       "% Trajetoria nominal com angulo inicial theta0 = 3 graus desconhecido pelo observador:\n"
       "% FF puro x MF com estados medidos x MF com observador (alpha = 3).\n"
       "% Gerado por gerar_figuras.py; dados: 06_observador.py (obs_nominaltheta0_*).",
       OBS, [("x", "y"), ("ex", "ey"), ("thx", "thy"), ("fx", "fy")], r"\tnominal", 2)
