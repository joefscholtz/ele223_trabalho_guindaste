# Ponte rolante: modelos, malha aberta, cenário e trajetórias

    uv sync
    uv run python scripts/run_all.py   # cerca de 2 min
    uv run pytest

| script | faz |
|---|---|
| 01_modal | modos, forma modal, FTs, lugar das raízes, postos |
| 02_malha_aberta | theta0 com u=0 e degraus: LTI, qLPV, NL |
| 03_cenario | A*, waypoints, obstáculos para o LaTeX |
| 04_trajetorias | trapézio, quíntico, grau 7; feedforward puro |

Parâmetros em `config/*.yaml`. Saídas em `out/{csv,tex,figs}`; `figs` é só para
conferência. Cada CSV/.tex traz o hash dos YAMLs que o geraram. Ainda não há
controladores nem observador.

## No LaTeX (rodando a partir de LaTex/)

    \input{../python/out/tex/metricas_trajetorias}
    \begin{axis}[xmin=0, xmax=1, ymin=0, ymax=0.5, axis equal image]
      \input{../python/out/tex/obstaculos_xy}
      \addplot table [x=xm, y=ym, col sep=comma] {../python/out/csv/uff_nominal_poly7.csv};
      \addlegendentry{RMSE $x$ = \metrica{uff_nominal_poly7-rmse_x} mm}
    \end{axis}

Ângulos nos CSVs das trajetórias em graus; nos CSVs `ma_*` em rad.
