"""Planeja o caminho e desenha as duas vistas."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from crane.config import config_hash, load, load_plant
from crane.export import out_path, write_csv, write_obstacles
from crane.planner import plan

p = load_plant()
sc = load("scenario", ("workspace", "boxes", "start", "goal", "inflation", "planner"))
tag = config_hash("plant", "scenario")

way = plan(sc, p.l_min, p.l_max)
print("waypoints (x, y, l):")
for i, w in enumerate(way):
    print(f"  {i}: {np.round(w, 3)}")
write_csv("caminho", {"x": way[:, 0], "y": way[:, 1], "l": way[:, 2], "z": -way[:, 2]}, tag)
write_obstacles(sc, tag)

fig, (top, side) = plt.subplots(2, 1, figsize=(7, 9))
for b in sc["boxes"]:
    w = b["x"][1] - b["x"][0]
    top.add_patch(Rectangle((b["x"][0], b["y"][0]), w, b["y"][1] - b["y"][0], color="0.6"))
    side.add_patch(Rectangle((b["x"][0], sc["floor_z"]), w,
                             b["top_z"] - sc["floor_z"], color="0.6"))
top.plot(way[:, 0], way[:, 1], "o-")
side.plot(way[:, 0], -way[:, 2], "o-")
top.set(xlim=sc["workspace"]["x"], ylim=sc["workspace"]["y"], xlabel="x [m]", ylabel="y [m]")
side.set(xlim=sc["workspace"]["x"], ylim=(sc["floor_z"], 0), xlabel="x [m]", ylabel="z [m]")
top.set_aspect("equal")
side.set_aspect("equal")
fig.tight_layout()
fig.savefig(out_path("figs", "cenario.png"), dpi=120)
