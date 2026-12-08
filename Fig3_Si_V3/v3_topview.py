#!/usr/bin/env python3
"""Top view of the FFC trivacancy along its threefold <111> axis: empty sites (open circles), the three
stretched-bond groups A, B, C, and the V- orbital (band 427 up) projected along the axis (filled contours)."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from pymatgen.io.vasp.outputs import Chgcar
plt.rcParams["font.family"] = ["Arial" if any("Arial" in f.name for f in fm.fontManager.ttflist) else "Liberation Sans", "DejaVu Sans"]
COL = {"O": "#c45a10", "C": "#1f5fad", "Ge": "#7a7a7a"}; NAME = {"O": "A", "C": "B", "Ge": "C"}

def panel(ax, fn, title, R=6.0, H=2.6):
    c = Chgcar.from_file(fn); s = c.poscar.structure; L = s.lattice
    sp = [str(x.specie) for x in s]; he = [i for i, e in enumerate(sp) if e == "He"]
    ref = s[he[0]].frac_coords
    Hc = np.array([L.get_cartesian_coords(s[i].frac_coords - np.round(s[i].frac_coords - ref)) for i in he]); c0 = Hc.mean(0)
    n = np.linalg.svd(Hc - c0)[2][2]; e1 = (Hc[0] - c0) - ((Hc[0] - c0) @ n) * n; e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    fc0 = L.get_fractional_coords(c0)
    def to2(cart): v = cart - c0; return np.array([v @ e1, v @ e2, v @ n])
    # atoms (minimum image around the centre)
    pos = {}
    for i, site in enumerate(s):
        f = site.frac_coords - np.round(site.frac_coords - fc0); p = to2(L.get_cartesian_coords(f))
        if np.hypot(p[0], p[1]) < R + 0.5 and abs(p[2]) < H + 1.5: pos[i] = p
    # orbital: density of grid points in the slab, projected
    rho = c.data["total"] / s.volume; N = np.array(rho.shape)
    g = np.stack(np.meshgrid(*[np.arange(k) / k for k in N], indexing="ij"), -1).reshape(-1, 3)
    g = g - np.round(g - fc0); P = (L.get_cartesian_coords(g) - c0) @ np.stack([e1, e2, n], 1)
    m = (np.abs(P[:, 2]) < H) & (np.hypot(P[:, 0], P[:, 1]) < R)
    h, xe, ye = np.histogram2d(P[m, 0], P[m, 1], bins=140, range=[[-R, R], [-R, R]], weights=rho.reshape(-1)[m])
    h = h / h.max()
    ax.contourf((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, h.T, levels=[0.15, 0.35, 0.6, 1.01], colors=["#fbe7a1", "#f6d35b", "#f2c200"], alpha=0.85, zorder=1)
    ids = [i for i in pos if sp[i] != "He"]
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            i, j = ids[a], ids[b]; d = np.linalg.norm(pos[i] - pos[j])
            if d < 2.5: ax.plot(*np.array([pos[i][:2], pos[j][:2]]).T, color="#b5bed6", lw=1.2, zorder=2)
            elif d < 2.85 and sp[i] == sp[j] and sp[i] in COL: ax.plot(*np.array([pos[i][:2], pos[j][:2]]).T, color=COL[sp[i]], lw=2.6, ls=(0, (2, 1.5)), zorder=3)
    for i, p in pos.items():
        e = sp[i]; z = 4 + p[2] * 0.01
        if e == "He": ax.scatter(p[0], p[1], s=110, facecolor="white", edgecolor="#333", lw=1.3, zorder=6)
        elif e in COL: ax.scatter(p[0], p[1], s=150, color=COL[e], edgecolor="k", lw=0.6, zorder=7)
        else: ax.scatter(p[0], p[1], s=30, color="#d5dbea", edgecolor="#8a95b5", lw=0.4, zorder=4)
    for e in COL:
        q = np.array([pos[i][:2] for i in pos if sp[i] == e]).mean(0); u = q / np.linalg.norm(q)
        ax.text(*(q + 1.25 * u), NAME[e], fontsize=17, weight="bold", color=COL[e], ha="center", va="center", zorder=9)
    ax.plot(0, 0, marker="^", ms=13, color="k", zorder=8)            # threefold axis
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=13)

fig, axs = plt.subplots(1, 2, figsize=(10.5, 5.6))
U = sys.argv[1]
panel(axs[0], U + "/V3_groups_parchg_disp0.0.vasp", "V⁻ minimum: electron on group A")
panel(axs[1], U + "/V3_groups_parchg_disp1.5.vasp", "past the crossing: electron on group B")
fig.text(0.5, 0.03, "View along the threefold ⟨111⟩ axis (▲). Open circles: the six empty lattice sites (a puckered ring).\n"
         "Each group: one Si displaced between two empty sites, bonded to two Si by stretched bonds (dashed). Yellow: V⁻ orbital, projected.",
         ha="center", fontsize=10.5, color="0.25")
fig.subplots_adjust(0.01, 0.12, 0.99, 0.93, wspace=0.04)
fig.savefig("v3_topview.png", dpi=250); fig.savefig("v3_topview.pdf"); print("ok")
