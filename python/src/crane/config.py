"""Leitura e validacao dos YAMLs."""
from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = ROOT / "config"
OUT_DIR = ROOT / "out"


def load(name: str, required: tuple[str, ...] = ()) -> dict:
    """Carrega config/<name>.yaml e confere as chaves obrigatorias."""
    path = CONFIG_DIR / f"{name}.yaml"
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    missing = [k for k in required if k not in data]
    if missing:
        raise KeyError(f"{path.name}: faltam as chaves {missing}")
    return data


def config_hash(*names: str) -> str:
    h = hashlib.sha256()
    for name in names:
        h.update((CONFIG_DIR / f"{name}.yaml").read_bytes())
    return h.hexdigest()[:10]


@dataclass(frozen=True)
class Plant:
    Mx: float
    My: float
    Ml: float
    m: float
    Dx: float
    Dy: float
    Dl: float
    g: float
    l_min: float
    l_max: float
    l0: float

    def __post_init__(self):
        bad = [k for k, v in vars(self).items() if v <= 0]
        if bad:
            raise ValueError(f"plant.yaml: valores devem ser positivos: {bad}")
        if not self.l_min <= self.l0 <= self.l_max:
            raise ValueError("plant.yaml: l0 fora de [l_min, l_max]")


def load_plant() -> Plant:
    d = load("plant", ("masses", "damping", "gravity", "cable"))
    return Plant(**d["masses"], **d["damping"], g=d["gravity"], **d["cable"])


def force_limits() -> "np.ndarray":
    """|f| maximo por eixo (x, y, l) = Ka * v_max (plant.yaml: actuators)."""
    import numpy as np
    a = load("plant", ("actuators",))["actuators"]
    return np.asarray(a["Ka"], dtype=float) * float(a["v_max"])
