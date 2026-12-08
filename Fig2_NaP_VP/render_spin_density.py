#!/usr/bin/env python3
"""Render the spin density of NaP V_P+ at the V0 geometry (q_1 disp 1.0) around the vacancy:
recentred on the P48–P52 midpoint, atoms within RCUT, isosurfaces +/- ISO (e/Å^3)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from skimage.measure import marching_cubes
from pymatgen.io.vasp.outputs import Chgcar
from matplotlib import font_manager as fm
plt.rcParams["font.family"] = "Arial" if any("Arial" in f.name for f in fm.fontManager.ttflist) else "Liberation Sans"

fn, out = sys.argv[1], sys.argv[2]
ISO = float(sys.argv[3]) if len(sys.argv) > 3 else 0.025
ELEV, AZIM = (float(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else (20, -60)
RCUT = 5.0
c = Chgcar.from_file(fn); s = c.poscar.structure; L = s.lattice
rho = c.data["total"] / s.volume                       # e/Å^3
N = np.array(rho.shape)
hi = {51: ("P52", "#d98c00"), 37: ("P38", "#d98c00"), 47: ("P48", "#1f5fad"), 35: ("P36", "#1f5fad")}
centre_f = (s[47].frac_coords + s[51].frac_coords + L.get_fractional_coords(
    (s[51].coords - s[47].coords) * 0) ) / 2
# use minimum image for the midpoint
d = s[51].frac_coords - s[47].frac_coords; d -= np.round(d); centre_f = s[47].frac_coords + d / 2
# roll grid so that the centre sits at the middle of the array
shift = np.round((0.5 - centre_f) * N).astype(int)
r = np.roll(rho, shift, axis=(0, 1, 2))
fshift = shift / N
def cart(frac): return L.get_cartesian_coords(frac)
C0 = cart(np.array([0.5, 0.5, 0.5]))

fig = plt.figure(figsize=(6.0, 5.6)); ax = fig.add_subplot(111, projection="3d")
for lev, col in ((ISO, "#f2c200"), (-ISO, "#22a6c9")):
    vol = r if lev > 0 else -r
    if vol.max() < abs(lev): continue
    v, f, _, _ = marching_cubes(vol, abs(lev))
    xyz = cart(v / N) - C0
    keep = np.linalg.norm(xyz, axis=1) < RCUT
    tri = f[keep[f].all(axis=1)]
    pc = Poly3DCollection(xyz[tri], facecolor=col, edgecolor="none", alpha=0.45)
    ax.add_collection3d(pc)
# atoms
pos = {}
for i, site in enumerate(s):
    fr = site.frac_coords + fshift; fr -= np.floor(fr)
    x = cart(fr) - C0
    if np.linalg.norm(x) < RCUT + 0.5: pos[i] = x
segs, segs_hi = [], []
ids = list(pos)
for a_ in range(len(ids)):
    for b_ in range(a_ + 1, len(ids)):
        i, j = ids[a_], ids[b_]
        if str(s[i].specie) == "P" and str(s[j].specie) == "P":
            dd = np.linalg.norm(pos[i] - pos[j])
            if dd < 2.5: segs.append([pos[i], pos[j]])
ax.add_collection3d(Line3DCollection(segs, colors="#7a5c8a", linewidths=2.2))
ax.plot(*np.array([pos[47], pos[51]]).T, ls=(0, (2, 2)), color="#b2182b", lw=2.0)
m0 = (pos[47] + pos[51]) / 2
LABELS = []
for i, x in pos.items():
    if i in hi:
        ax.scatter(*x, s=230, color=hi[i][1], edgecolor="k", lw=0.6, depthshade=False, zorder=5)
        import matplotlib.patheffects as pe
        o = x - m0; o = o / (np.linalg.norm(o) + 1e-9)
        LABELS.append((x + 1.15 * o, hi[i][0], "k"))
    elif str(s[i].specie) == "P":
        ax.scatter(*x, s=90, color="#b9a3c9", edgecolor="#555", lw=0.4, depthshade=False)
    else:
        ax.scatter(*x, s=35, color="#cfcfcf", edgecolor="#888", lw=0.3, depthshade=False)
m = (pos[47] + pos[51]) / 2
import matplotlib.patheffects as pe
LABELS.append((m + np.array([0, 0, -0.9]), "3.75 Å", "#b2182b"))
lim = 3.6
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
ax.set_box_aspect((1, 1, 1)); ax.set_axis_off(); ax.view_init(elev=ELEV, azim=AZIM)
fig.subplots_adjust(0, 0, 1, 1)
from mpl_toolkits.mplot3d import proj3d
fig.canvas.draw()
for x, t, col in LABELS:
    x2, y2, _ = proj3d.proj_transform(x[0], x[1], x[2], ax.get_proj())
    fx, fy = fig.transFigure.inverted().transform(ax.transData.transform((x2, y2)))
    fig.text(fx, fy, t, ha="center", va="center", fontsize=13, weight="bold", color=col,
             path_effects=[pe.withStroke(linewidth=3, foreground="white")])
fig.text(0.02, 0.02, f"yellow: spin up, blue: spin down (±{ISO:g} e/Å$^3$)", fontsize=11, color="0.25")
fig.savefig(out, dpi=250, bbox_inches="tight", pad_inches=0.05)
print("written", out, " max", rho.max(), "min", rho.min())
