#!/usr/bin/env python3
"""V3 in Si, V- (q = -1) band 427 spin up: weight of the orbital on the three equivalent stretched-bond groups
A = Si66, 13, 192; B = Si24, 96, 147; C = Si93, 75, 170 (PROCAR, printed 2026-11-02). Q = disp * Q_diff, Q = 0 at V-."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
plt.rcParams["font.family"] = "Arial" if any("Arial" in f.name for f in fm.fontManager.ttflist) else "Liberation Sans"
plt.rcParams["font.size"] = 11
disp = np.array([-1.5,-1.0,-0.5,-0.2,-0.1,0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.5,2.0])
A = np.array([.452,.509,.542,.563,.563,.565,.561,.560,.560,.559,.554,.552,.544,.536,.521,.463,.023,.020,.020,.023])
B = np.array([.018,.013,.014,.011,.011,.011,.011,.011,.011,.014,.015,.015,.015,.016,.013,.020,.460,.463,.470,.465])
C = np.array([.018,.016,.016,.014,.014,.014,.017,.017,.017,.017,.018,.018,.018,.019,.016,.024,.020,.020,.020,.020])
QD = 1.987; Q = disp * QD
fig, ax = plt.subplots(figsize=(5.2, 2.9))
ax.axvspan(QD + 0.1 * QD / 2, 4.3, color="#e8e8e8", lw=0)
ax.plot(Q, A, "o-", color="#c45a10", ms=5, label="group A (Si66, 13, 192)")
ax.plot(Q, B, "s-", color="#1f5fad", ms=5, label="group B (Si24, 96, 147)")
ax.plot(Q, C, "^-", color="0.5", ms=4.5, label="group C (Si93, 75, 170)")
ax.axvline(0, color="0.4", ls=":", lw=1); ax.axvline(QD, color="0.4", ls=":", lw=1)
for qx in (1.01, 2.06):
    ax.axvline(qx, color="#b2182b", ls="--", lw=1)
ax.text(0.05, 0.30, "V$^-$\nminimum", fontsize=9, color="0.3")
ax.text(1.05, 0.07, "capture\ncrossings", fontsize=9, color="#b2182b")
ax.text(QD + 0.3, 0.12, "not used\nin the fit", fontsize=9, color="0.35")
ax.text(QD - 0.05, 0.615, "V$^0$", fontsize=9, color="0.3", ha="right")
ax.set_xlim(-3.2, 4.3); ax.set_ylim(-0.02, 0.66)
ax.set_xlabel("Q (amu$^{1/2}$ Å), Q = 0 at the V$^-$ geometry")
ax.set_ylabel("weight of the V$^-$ orbital")
ax.legend(fontsize=8.5, frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.36))
fig.tight_layout()
for ext in ("pdf", "png"): fig.savefig(f"v3_group_weights.{ext}", dpi=300)
