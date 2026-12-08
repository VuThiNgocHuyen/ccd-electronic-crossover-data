#!/usr/bin/env python3
"""Render the V- orbital (band 427 up) of V3 in Si around the trivacancy from a file written by mark_v3_groups.py
(group A = O, B = C, C = Ge, empty lattice sites = He). Same view and isovalue for every file.
  python render_v3_orbital.py <file> <out.png> <iso e/Å^3> <elev> <azim> <title>"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from mpl_toolkits.mplot3d import proj3d
from skimage.measure import marching_cubes
from pymatgen.io.vasp.outputs import Chgcar
from matplotlib import font_manager as fm
plt.rcParams["font.family"] = "Arial" if any("Arial" in f.name for f in fm.fontManager.ttflist) else "Liberation Sans"

fn, out, ISO, ELEV, AZIM = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
TITLE = sys.argv[6] if len(sys.argv) > 6 else ""
RCUT, LIM = 6.0, 4.6
c = Chgcar.from_file(fn); s = c.poscar.structure; L = s.lattice
rho = c.data["total"] / s.volume; N = np.array(rho.shape)
print(fn, "max", rho.max())
sp = [str(x.specie) for x in s]
he = [i for i, e in enumerate(sp) if e == "He"]
ref = s[he[0]].frac_coords
fr = np.array([s[i].frac_coords - np.round(s[i].frac_coords - ref) for i in he])
centre_f = fr.mean(axis=0)
shift = np.round((0.5 - centre_f) * N).astype(int)
r = np.roll(rho, shift, axis=(0, 1, 2)); fshift = shift / N
cart = lambda f: L.get_cartesian_coords(f); C0 = cart(np.array([0.5, 0.5, 0.5]))
pos = {}
for i, site in enumerate(s):
    f = site.frac_coords + fshift; f -= np.floor(f); x = cart(f) - C0
    if np.linalg.norm(x) < RCUT: pos[i] = x
COL = {"O": "#c45a10", "C": "#1f5fad", "Ge": "#8c8c8c"}
NAME = {"O": "A", "C": "B", "Ge": "C"}

fig = plt.figure(figsize=(6.0, 5.8)); ax = fig.add_subplot(111, projection="3d")
v, f, _, _ = marching_cubes(r, ISO)
xyz = cart(v / N) - C0; keep = np.linalg.norm(xyz, axis=1) < RCUT
tri = f[keep[f].all(axis=1)]
ax.add_collection3d(Poly3DCollection(xyz[tri], facecolor="#f2c200", edgecolor="none", alpha=0.45))
normal, stretched = [], {}
ids = [i for i in pos if sp[i] != "He"]
for a_ in range(len(ids)):
    for b_ in range(a_ + 1, len(ids)):
        i, j = ids[a_], ids[b_]; d = np.linalg.norm(pos[i] - pos[j])
        if d < 2.5: normal.append([pos[i], pos[j]])
        elif d < 2.85 and sp[i] == sp[j] and sp[i] in COL:
            stretched.setdefault(sp[i], []).append([pos[i], pos[j]])
ax.add_collection3d(Line3DCollection(normal, colors="#9aa7c7", linewidths=1.6))
for e, segs in stretched.items():
    ax.add_collection3d(Line3DCollection(segs, colors=COL[e], linewidths=3.0, linestyles=(0, (2, 1.5))))
LABELS = []
for i, x in pos.items():
    e = sp[i]
    if e == "He":
        ax.scatter(*x, s=70, facecolor="none", edgecolor="#555", lw=1.0, depthshade=False)
    elif e in COL:
        ax.scatter(*x, s=170, color=COL[e], edgecolor="k", lw=0.6, depthshade=False)
    else:
        ax.scatter(*x, s=45, color="#c9d1e6", edgecolor="#7a86a8", lw=0.4, depthshade=False)
for e in COL:
    g = np.array([pos[i] for i in pos if sp[i] == e])
    if len(g): 
        cg = g.mean(axis=0); o = cg / (np.linalg.norm(cg) + 1e-9)
        LABELS.append((cg + 1.6 * o, NAME[e], COL[e]))
ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM); ax.set_zlim(-LIM, LIM)
ax.set_box_aspect((1, 1, 1)); ax.set_axis_off(); ax.view_init(elev=ELEV, azim=AZIM)
fig.subplots_adjust(0, 0, 1, 1); fig.canvas.draw()
for x, t, col in LABELS:
    x2, y2, _ = proj3d.proj_transform(x[0], x[1], x[2], ax.get_proj())
    fx, fy = fig.transFigure.inverted().transform(ax.transData.transform((x2, y2)))
    fig.text(fx, fy, t, ha="center", va="center", fontsize=20, weight="bold", color=col,
             path_effects=[pe.withStroke(linewidth=3.5, foreground="white")])
if TITLE: fig.text(0.03, 0.95, TITLE, fontsize=15, color="0.15")
fig.text(0.03, 0.02, f"open circles: empty lattice sites; yellow: V$^-$ orbital ({ISO:g} e/Å$^3$)", fontsize=11, color="0.3")
fig.savefig(out, dpi=250, bbox_inches="tight", pad_inches=0.05); print("written", out)
