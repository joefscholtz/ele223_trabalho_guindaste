"""Refaz o que esta no T1: modos, forma modal, FTs, lugar das raizes, postos."""

import numpy as np

from crane.config import config_hash, load_plant
from crane.export import write_csv, write_table
from crane.lti_models import (
    axis_matrices,
    pbh,
    ctrb_obsv,
    modal_form,
    transfer_function,
)

p, tag = load_plant(), config_hash("plant")
np.set_printoptions(precision=4, linewidth=120)

for axis in ("x", "y", "l"):
    lam, V, Bbar, Cbar = modal_form(axis, p)
    num_, den = transfer_function(axis, p)
    print(f"\n=== subsistema {axis} (l0 = {p.l0} m) ===")
    print("autovalores:", lam, "\nV =\n", V, "\nBbar =", Bbar, "\nCbar =", Cbar)
    print("FT num:", num_, "\nFT den:", den)

# lugar das raizes (mesmas colunas do CSV do Octave)
ls = np.linspace(p.l_min, p.l_max, 500)
cols = {"l": ls}
for axis in ("x", "y"):
    poles = []
    for l in ls:
        e = np.linalg.eigvals(axis_matrices(axis, p, l)[0])
        poles.append(e[np.lexsort((-e.real, np.round(e.imag, 9)))])
    poles = np.array(poles)
    for i in range(4):
        cols[f"Re{axis.upper()}{i + 1}"] = poles[:, i].real
        cols[f"Im{axis.upper()}{i + 1}"] = poles[:, i].imag
write_csv("lugar_das_raizes", cols, tag)


def fmt(z):
    re = f"{z.real:.4f}".replace(".", "{,}")
    if z.imag == 0:
        return f"${re}$"
    im = f"{abs(z.imag):.4f}".replace(".", "{,}")
    return f"${re} {'+' if z.imag > 0 else '-'} {im}j$"


rows = []
print("\nPBH: eixo, l, lambda, posto [lI-A|B], posto [lI-A;C]")
for axis, lengths in (
    ("x", (p.l_min, p.l0, p.l_max)),
    ("y", (p.l_min, p.l0, p.l_max)),
    ("l", (p.l0,)),
):
    for l in lengths:
        for lam, rc, ro in pbh(axis, p, l):
            print(f"{axis} {l:5.2f} {lam:.4f}  {rc}  {ro}")
            label = "--" if axis == "l" else f"{l:.2f}".replace(".", "{,}")
            rows.append([f"${axis}$", label, fmt(lam), str(rc), str(ro)])
write_table(
    "controlabilidade",
    [
        "Eixo",
        "$l$ (m)",
        r"$\lambda$",
        r"posto $[\lambda I - A \mid B]$",
        r"posto $\left[\begin{smallmatrix}\lambda I - A\\ C\end{smallmatrix}\right]$",
    ],
    rows,
    tag,
)
