#!/usr/bin/env python3
"""NaP V_P+ (q = +1, ISPIN 2): total |magnetic moment| vs P48–P52 distance.
Data: OUTCAR-finish (magnetization (x), LORBIT 10) and POSCAR of q_1/disp_* (printed 2026-11-02).
Q (top axis) in the frame of the KS + CCD figure: Q = 0 at the V0 geometry, Q = (1 - disp) * Q_diff."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
plt.rcParams["font.family"] = "Arial" if any("Arial" in f.name for f in fm.fontManager.ttflist) else "Liberation Sans"
plt.rcParams["font.size"] = 11
disp = np.array([-0.2,-0.1,0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2])
m    = np.array([0,0,0,0,0,0,0,0,0,0,0.007,0.551,0.593,0.622,0.643])
d    = np.array([1.949,2.099,2.250,2.400,2.550,2.700,2.851,3.001,3.151,3.302,3.452,3.602,3.752,3.903,4.053])
QD = 8.016; Qx = 0.219                                   # hole capture crossing (plot_ks_ccd, stage_s001)
slope, icpt = np.polyfit(disp, d, 1)
d_of_Q = lambda Q: icpt + slope * (1 - np.asarray(Q) / QD)
Q_of_d = lambda x: (1 - (np.asarray(x) - icpt) / slope) * QD
dx = d_of_Q(Qx)

fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.axvspan(3.53, 4.25, color="#f3d9c4", alpha=0.6, lw=0)
ax.plot(d, m, "o-", color="#c45a10", ms=5)
ax.axvline(d[2], color="0.4", ls=":", lw=1); ax.axvline(d[12], color="0.4", ls=":", lw=1)
ax.axvline(dx, color="#b2182b", ls="--", lw=1.2)
ax.text(d[2] + 0.04, 0.50, "V$^+$ minimum\nP48–P52 bonded", fontsize=9, color="0.25")
ax.annotate("V$^0$ minimum, P48–P52 broken", xy=(d[12], 0.17), xytext=(2.40, 0.17), fontsize=9, color="0.25",
            va="center", arrowprops=dict(arrowstyle="->", color="0.4", lw=0.8))
ax.annotate("hole capture crossing", xy=(dx, 0.31), xytext=(2.40, 0.31), fontsize=9, color="#b2182b",
            va="center", arrowprops=dict(arrowstyle="->", color="#b2182b", lw=0.8))
ax.text(3.50, 0.70, "spin polarized V$^+$ (open shell)", fontsize=9, color="#8a3b07", ha="right")
ax.set_xlim(1.9, 4.25); ax.set_ylim(-0.03, 0.76)
ax.set_xlabel("P48–P52 distance (Å)"); ax.set_ylabel("Σ|m| on atoms (μ$_B$)")
top = ax.secondary_xaxis("top", functions=(Q_of_d, d_of_Q))
top.set_xlabel("Q (amu$^{1/2}$ Å), Q = 0 at the V$^0$ geometry")
fig.tight_layout()
for ext in ("pdf", "png"): fig.savefig(f"nap_Vp_spin_vs_PP.{ext}", dpi=300)
print(f"fit d = {icpt:.3f} + {slope:.3f} disp ; crossing at d = {dx:.3f} Å (Q = {Qx})")
