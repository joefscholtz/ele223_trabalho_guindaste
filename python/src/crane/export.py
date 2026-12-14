"""Saidas para o LaTeX: CSV (PGFPlots), tabelas e figuras de conferencia."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .config import OUT_DIR


def out_path(*parts: str) -> Path:
    path = OUT_DIR.joinpath(*parts)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def write_csv(name: str, columns: dict[str, np.ndarray], tag: str,
              points: int | None = None) -> Path:
    data = np.column_stack(list(columns.values()))
    if points and len(data) > points:
        data = data[np.unique(np.linspace(0, len(data) - 1, points).astype(int))]
    path = out_path("csv", f"{name}.csv")
    with path.open("w", encoding="utf-8") as fh:
        fh.write(f"# config: {tag}\n")
        fh.write(",".join(columns) + "\n")
        np.savetxt(fh, data, delimiter=",", fmt="%.8g")
    return path


def num(value: float, digits: int = 3) -> str:
    """Numero com virgula decimal para o LaTeX."""
    if value != 0 and (abs(value) >= 1e4 or abs(value) < 1e-3):
        mantissa, exp = f"{value:.2e}".split("e")
        return rf"${mantissa.replace('.', '{,}')} \times 10^{{{int(exp)}}}$"
    return "$" + f"{value:.{digits}f}".replace(".", "{,}") + "$"


def fixed(value: float) -> str:
    return "$" + f"{value:.2f}".replace(".", "{,}") + "$"


def write_table(name: str, header: list[str], rows: list[list], tag: str) -> Path:
    lines = [f"% config: {tag}", r"\renewcommand{\arraystretch}{1.2}",
             r"\begin{tabular}{l" + "r" * (len(header) - 1) + "}",
             r"\hline", " & ".join(header) + r" \\", r"\hline"]
    for row in rows:
        lines.append(" & ".join(c if isinstance(c, str) else num(c) for c in row) + r" \\")
    lines += [r"\hline", r"\end{tabular}", ""]
    path = out_path("tex", f"{name}.tex")
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_grouped_table(name: str, header: list[str], groups: list[tuple[str, list[list]]],
                        tag: str) -> Path:
    """Tabela com a primeira coluna agrupada: rotulo uma vez (\\multirow) e \\hline entre grupos."""
    lines = [f"% config: {tag}", r"\renewcommand{\arraystretch}{1.2}",
             r"\begin{tabular}{l" + "r" * (len(header) - 1) + "}",
             r"\hline", " & ".join(header) + r" \\", r"\hline"]
    for k, (label, rows) in enumerate(groups):
        if k:
            lines.append(r"\hline")
        for i, row in enumerate(rows):
            first = rf"\multirow{{{len(rows)}}}{{*}}{{{label}}}" if i == 0 else ""
            cells = [c if isinstance(c, str) else num(c) for c in row]
            lines.append(" & ".join([first] + cells) + r" \\")
    lines += [r"\hline", r"\end{tabular}", ""]
    path = out_path("tex", f"{name}.tex")
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def write_metric_macros(name: str, values: dict[str, float], tag: str) -> Path:
    r"""Uso no LaTeX: \metrica{<caso>-<metrica>}."""
    lines = [f"% config: {tag}",
             r"\providecommand{\metrica}[1]{\csname met-#1\endcsname}"]
    for key, value in values.items():
        lines.append(rf"\expandafter\def\csname met-{key}\endcsname{{{fixed(value)}}}")
    path = out_path("tex", f"{name}.tex")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_obstacles(sc: dict, tag: str) -> list[Path]:
    """Comandos \\draw para usar dentro de um ambiente axis do PGFPlots."""
    def rect(x0, y0, x1, y1, style):
        return (rf"\draw[{style}] (axis cs:{x0:.3f},{y0:.3f}) rectangle "
                rf"(axis cs:{x1:.3f},{y1:.3f});")
    top, side = [f"% config: {tag}"], [f"% config: {tag}"]
    floor = sc["floor_z"]
    for b in sc["boxes"]:
        top.append(rect(b["x"][0], b["y"][0], b["x"][1], b["y"][1], "fill=gray!45"))
        side.append(rect(b["x"][0], floor, b["x"][1], b["top_z"], "fill=gray!45"))
    paths = []
    for name, lines in (("obstaculos_xy", top), ("obstaculos_xz", side)):
        path = out_path("tex", f"{name}.tex")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        paths.append(path)
    return paths
