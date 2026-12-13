"""A* em (x, y, l) com obstaculos inflados e simplificacao em trechos.

Cada trecho move so (x, y) em linha reta, ou so l.
"""
from __future__ import annotations

import heapq
import itertools

import numpy as np


def clearance(points: np.ndarray, sc: dict, h_infl=0.0, v_infl=0.0) -> np.ndarray:
    """Folga com sinal entre o centro da carga (N,3) e caixas/chao.

    h_infl e v_infl expandem as caixas na horizontal e na vertical.
    Negativo = dentro do obstaculo inflado.
    """
    points = np.atleast_2d(points)
    z = points[:, 2]
    best = z - (sc["floor_z"] + v_infl)
    h = np.broadcast_to(np.asarray(h_infl, dtype=float), z.shape)
    for b in sc["boxes"]:
        # distancia com sinal ate a caixa inflada (lados e topo)
        dx = np.maximum(b["x"][0] - h - points[:, 0], points[:, 0] - b["x"][1] - h)
        dy = np.maximum(b["y"][0] - h - points[:, 1], points[:, 1] - b["y"][1] - h)
        dz = z - (b["top_z"] + v_infl)
        d = np.stack([dx, dy, dz], axis=1)
        outside = np.linalg.norm(np.maximum(d, 0.0), axis=1)
        inside = np.minimum(d.max(axis=1), 0.0)
        best = np.minimum(best, outside + inside)
    return best


def inflation(l, sc: dict):
    """(horizontal, vertical) em funcao do comprimento do cabo."""
    inf = sc["inflation"]
    base = sc["load_radius"] + inf["tracking_error"]
    return base + np.asarray(l) * inf["theta_max_rad"], base


def is_free(xyl: np.ndarray, sc: dict) -> np.ndarray:
    xyl = np.atleast_2d(xyl)
    h, v = inflation(xyl[:, 2], sc)
    pts = np.column_stack([xyl[:, 0], xyl[:, 1], -xyl[:, 2]])
    return clearance(pts, sc, h, v) >= -1e-9


def segment_free(a, b, sc: dict) -> bool:
    n = int(np.linalg.norm(np.subtract(b, a)) / 0.005) + 2
    return bool(is_free(np.linspace(a, b, n), sc).all())


def shortest_links(run: list, sc: dict) -> list:
    """Menor numero de retas (depois menor comprimento) sobre os pontos do trecho."""
    best = [(0, 0.0, -1)] + [(10**9, 0.0, -1)] * (len(run) - 1)
    for b in range(1, len(run)):
        for a in range(b):
            cand = (best[a][0] + 1, best[a][1] + float(np.linalg.norm(run[b] - run[a])), a)
            if cand[:2] < best[b][:2] and (b == a + 1 or segment_free(run[a], run[b], sc)):
                best[b] = cand
    out, b = [], len(run) - 1
    while b > 0:
        out.append(run[b])
        b = best[b][2]
    return out[::-1]


def merge_corners(way: np.ndarray, sc: dict, short: float = 0.08) -> np.ndarray:
    """Elimina segmentos (x,y) muito curtos b-c: troca b, c pelo cruzamento ab x cd."""
    way = list(way)
    i = 0
    while i + 3 < len(way):
        a, b, c, d = way[i:i + 4]
        flat = np.isclose([b[2], c[2], d[2]], a[2]).all()
        if flat and np.linalg.norm(c[:2] - b[:2]) < short:
            M = np.column_stack([b[:2] - a[:2], c[:2] - d[:2]])
            if abs(np.linalg.det(M)) > 1e-9:
                k = np.linalg.solve(M, d[:2] - a[:2])[0]
                x = np.array([*(a[:2] + k * (b[:2] - a[:2])), a[2]])
                if segment_free(a, x, sc) and segment_free(x, d, sc):
                    way[i + 1:i + 3] = [x]
                    continue
        i += 1
    return np.array(way)


def plan(sc: dict, l_min: float, l_max: float) -> np.ndarray:
    """Retorna os waypoints (N, 3) em (x, y, l)."""
    res, penalty = sc["planner"]["resolution"], sc["planner"]["switch_penalty"]
    lo = np.array([sc["workspace"]["x"][0], sc["workspace"]["y"][0], l_min])
    hi = np.array([sc["workspace"]["x"][1], sc["workspace"]["y"][1], l_max])
    axes = [np.linspace(a, b, int(round((b - a) / res)) + 1) for a, b in zip(lo, hi)]
    shape = tuple(len(a) for a in axes)
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    free = is_free(grid, sc).reshape(shape)

    def node(w):
        xyl = np.array([w["x"], w["y"], w["l"]])
        i = tuple(int(np.argmin(np.abs(a - v))) for a, v in zip(axes, xyl))
        if not free[i]:
            raise ValueError(f"ponto {w} em colisao no mapa inflado")
        return i

    def coord(i):
        return np.array([a[k] for a, k in zip(axes, i)])

    start, goal = node(sc["start"]), node(sc["goal"])
    # movimento: (di, dj, dk, tipo): tipo 0 = (x,y), 1 = l
    moves = [(i, j, 0, 0) for i, j in itertools.product((-1, 0, 1), repeat=2) if i or j]
    moves += [(0, 0, -1, 1), (0, 0, 1, 1)]
    first = (start, -1)
    cost, parent = {first: 0.0}, {first: None}
    queue = [(0.0, 0.0, first)]
    end = None
    while queue:
        _, g, state = heapq.heappop(queue)
        if g > cost[state]:
            continue
        cur, kind = state
        if cur == goal:
            end = state
            break
        for di, dj, dk, mk in moves:
            nxt = (cur[0] + di, cur[1] + dj, cur[2] + dk)
            if not all(0 <= n < s for n, s in zip(nxt, shape)) or not free[nxt]:
                continue
            step = np.linalg.norm(coord(nxt) - coord(cur))
            new = g + step + (penalty if kind not in (-1, mk) else 0.0)
            key = (nxt, mk)
            if new < cost.get(key, np.inf):
                cost[key], parent[key] = new, state
                h = np.linalg.norm(coord(nxt) - coord(goal))
                heapq.heappush(queue, (new + h, new, key))
    if end is None:
        raise RuntimeError("sem caminho viavel")
    path = []
    while end is not None:
        path.append(end)
        end = parent[end]
    path.reverse()

    # agrupa trechos do mesmo tipo e encurta por linha de visada
    points = [coord(n) for n, _ in path]
    kinds = [k for _, k in path][1:]
    way = [points[0]]
    i = 0
    while i < len(kinds):
        j = i
        while j < len(kinds) and kinds[j] == kinds[i]:
            j += 1
        way += shortest_links(points[i:j + 1], sc)
        i = j
    way = np.array(way)
    # troca os pontos arredondados pela grade pelos valores exatos do YAML
    for idx, w in ((start, sc["start"]), (goal, sc["goal"])):
        snapped = coord(idx)
        same_xy = np.all(np.isclose(way[:, :2], snapped[:2]), axis=1)
        way[same_xy, :2] = w["x"], w["y"]
        way[same_xy & np.isclose(way[:, 2], snapped[2]), 2] = w["l"]
    if not all(segment_free(a, b, sc) for a, b in zip(way[:-1], way[1:])):
        raise RuntimeError("caminho colide apos ajustar inicio/fim")
    return merge_corners(way, sc)
