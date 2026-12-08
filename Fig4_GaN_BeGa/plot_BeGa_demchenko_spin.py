#!/usr/bin/env python3
"""Be_Ga in GaN: CCD in Demchenko's style (PRL 126, 027401 (2021), Fig. of Be⁻ / Be⁰ deep + shallow).

Frame: Q = 0 at the Be⁻ minimum, deep Be⁰ polaron at Q = −Q_diff; energies relative to the Be⁻ minimum.
Curves (all from the DFT points of this work):
  black        Be⁻                         (q_-1 points, cubic spline; local quadratic only outside the data, dotted)
  orange       Be⁰ + e⁻ (adiabatic)        (all q_0 points: deep polaron + shallow branch; = Demchenko's orange curve)
  red dashed   Be⁰ + e⁻ (diabatic deep)    (harmonic fit of the localized q_0 points, disp ≤ LOCMAX)
  black dashed Be⁻ + E_g
  star         relaxed shallow Be⁰ (off the 1D path)
Be⁰ + e⁻ lies E_g − ε(0/−) above the Be⁻ minimum (electron at the CBM).

Run in .../GaN_Be_Ga/ccd/Be_Ga1_-1_0 (after make_stage_ccds_BeGa.sh):
  python plot_BeGa_demchenko.py --eps 0.565 --shallow-dE 0.221 --shallow-dq 0.047 --out ccd_BeGa_demchenko.pdf
"""
import argparse, glob, json, os
import numpy as np
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def points(path):
    d = json.load(open(path))
    P = sorted((p["spec"]["Q"], p["energy"] + p.get("ccd_correction_energy", 0.0), bool(p.get("is_shallow") or False))
               for p in d["original_single_points"]["single_points"])
    Q = np.array([p[0] for p in P]); E = np.array([p[1] for p in P]); S = np.array([p[2] for p in P], bool)
    print(f"{path}: {S.sum()} of {len(S)} points is_shallow (drawn open)")
    return d["spec"]["Q_diff"], Q, E, S


def read_eig(d, spin):
    L = open(os.path.join(d, "EIGENVAL")).readlines()
    isp = int(L[0].split()[3]); nb = int(L[5].split()[2])
    r = [L[8 + b].split() for b in range(nb)]
    ce, co = ((1, 3) if spin == "up" else (2, 4)) if isp == 2 else (1, 2)
    return np.array([float(x[ce]) for x in r]), np.array([float(x[co]) for x in r])


def ks_rows(pattern, spin, qmap):
    rows = []
    for d in sorted(glob.glob(pattern)):
        sp = os.path.join(d, "single_point_spec.json")
        if not (os.path.isfile(sp) and os.path.isfile(os.path.join(d, "EIGENVAL"))):
            continue
        e, o = read_eig(d, spin); rows.append((qmap(json.load(open(sp))["Q"]), e, o))
    return rows


def crossings(f, g, lo, hi, n=20001):
    x = np.linspace(lo, hi, n); d = f(x) - g(x); out = []
    for i in range(n - 1):
        if d[i] == 0 or d[i] * d[i + 1] < 0:
            xc = x[i] - d[i] * (x[i + 1] - x[i]) / (d[i + 1] - d[i]); out.append((xc, float(f(xc))))
    return out


ap = argparse.ArgumentParser()
ap.add_argument("--q0", default="stage_all/q_0/potential_curve.json")
ap.add_argument("--qm1", default="stage_all/q_-1/potential_curve.json")
ap.add_argument("--ccd-init", default="ccd_init.json")
ap.add_argument("--eps", type=float, default=0.565, help="ε(0/−) − E_VBM (eV, eFNV corrected)")
ap.add_argument("--locmax", type=float, default=0.6, help="deep branch: q_0 points with disp ≤ LOCMAX")
ap.add_argument("--shallow-dE", type=float, default=0.221, help="E(relaxed shallow) − E(deep polaron)")
ap.add_argument("--shallow-dq", type=float, default=0.047, help="component of Q(Be⁻ → shallow) along the line toward deep")
ap.add_argument("--ks-q0", default="q_0/disp_*", help="Be⁰ directories for the KS panel (spin down, hole band)")
ap.add_argument("--ks-qm1", default="q_-1/disp_*", help="Be⁻ directories for the KS panel (spin up)")
ap.add_argument("--band", type=int, default=1345, help="highlighted band (hole in Be⁰ spin down / top occupied in Be⁻)")
ap.add_argument("--bands", nargs=2, type=int, default=[1341, 1347])
ap.add_argument("--no-ks", action="store_true")
ap.add_argument("--star", action="store_true", help="also draw the relaxed shallow Be0 (off the 1D path)")
ap.add_argument("--ks-height", type=float, default=1.9)
ap.add_argument("--qrange", nargs=2, type=float, default=None, help="Q range of the plot (default: all data points + 0.4)")
ap.add_argument("--ylim", nargs=2, type=float, default=None, help="energy range of the CCD panel (default: from the data)")
ap.add_argument("--out", default="ccd_BeGa_demchenko.pdf")
a = ap.parse_args()

ci = json.load(open(a.ccd_init)); Eg = ci["cbm"] - ci["vbm"]
off = Eg - a.eps                                   # Be⁰ + e⁻ minimum above the Be⁻ minimum
qd, Q0, E0, S0 = points(a.q0)                          # Be⁰ in its own frame: deep at 0, Be⁻ geometry at qd
qd1, Qm, Em, Sm = points(a.qm1)                        # Be⁻ in its own frame: Be⁻ at 0, deep geometry at qd
# Demchenko frame: Q_D = Q_q0 − qd  (deep at −qd);  Q_D = −Q_qm1
x0 = Q0 - qd; y0 = E0 - E0.min() + off
xm = -Qm;     ym = Em - Em.min()
o0, om = np.argsort(x0), np.argsort(xm)
ad = CubicSpline(x0[o0], y0[o0])                   # adiabatic Be⁰ + e⁻
mm = CubicSpline(xm[om], ym[om])                   # Be⁻
# Be⁻ outside the data: local quadratic fits of the outer points on each side (extrapolation only)
L_ = np.poly1d(np.polyfit(xm[xm < xm.min() + 1.5], ym[xm < xm.min() + 1.5], 2))
R_ = np.poly1d(np.polyfit(xm[xm > -0.9], ym[xm > -0.9], 2))
def mm_h(q):
    q = np.asarray(q, dtype=float)
    return np.where(q < xm.min(), L_(q), np.where(q > xm.max(), R_(q), mm(np.clip(q, xm.min(), xm.max()))))
loc = Q0 <= a.locmax * qd + 1e-6
cd = np.polyfit(x0[loc], y0[loc], 2); deep = np.poly1d(cd)   # diabatic deep Be⁰ + e⁻ (harmonic)
Qdeep = -cd[1] / (2 * cd[0]); Edeep = deep(Qdeep)

lo_d, hi_d = x0.min(), x0.max()
xs = np.linspace(lo_d, hi_d, 4001)
yad = ad(xs)
# extrema of the adiabatic Be⁰ + e⁻ curve
i_deep = np.argmin(np.where(xs < -1.5, yad, 9)); i_sh = np.argmin(np.where(xs > -0.6, yad, 9))
win = (xs > xs[i_deep]) & (xs < xs[i_sh]); i_top = np.where(win)[0][np.argmax(yad[win])]
Q_sh_rel, E_sh_rel = -a.shallow_dq, off + a.shallow_dE
print(f"E_g = {Eg:.3f} eV, ε(0/−) = {a.eps:.3f} eV, Be⁰ + e⁻ minimum at {off:.3f} eV above Be⁻; Q_diff = {qd:.3f}")
print("Extrema (Demchenko frame: Be⁻ at Q = 0, energies relative to the Be⁻ minimum)")
print(f"  deep Be⁰ minimum      Q = {xs[i_deep]:+.3f}  E = {yad[i_deep]:.3f} eV  (deep ZPL)")
print(f"  hump (adiabatic max)  Q = {xs[i_top]:+.3f}  E = {yad[i_top]:.3f} eV  -> shallow-to-deep barrier {yad[i_top] - yad[i_sh]:.3f} (on path), {yad[i_top] - E_sh_rel:.3f} (from relaxed shallow)")
print(f"  shallow (on path)     Q = {xs[i_sh]:+.3f}  E = {yad[i_sh]:.3f} eV")
print(f"  shallow (relaxed)     Q ≈ {Q_sh_rel:+.3f}  E = {E_sh_rel:.3f} eV  (shallow ZPL; off-path)")
print(f"  Be⁻ + E_g minimum     Q = 0  E = {Eg:.3f} eV")
print(f"  diabatic deep (harmonic, disp ≤ {a.locmax}): minimum Q = {Qdeep:+.3f}, E = {Edeep:.3f}")
print("Crossings")
hc = crossings(lambda q: deep(q), lambda q: mm_h(q) + Eg, -qd, 1.0)
for q, e in hc:
    print(f"  hole capture C_p (deep Be⁰ + e⁻ × Be⁻ + E_g):  Q = {q:+.3f}, E = {e:.3f}, barrier from Be⁻ + E_g minimum {e - Eg:.3f} eV")
if not hc: print("  hole capture: no crossing of the diabatic deep curve with Be⁻ + E_g in [−Q_diff, 1]")
ha = crossings(ad, lambda q: mm(q) + Eg, lo_d, hi_d)
print("  adiabatic Be⁰ + e⁻ × Be⁻ + E_g:", "; ".join(f"Q = {q:+.3f}, E = {e:.3f}" for q, e in ha) or "none (shallow branch stays below)")
ec = crossings(lambda q: deep(q), lambda q: mm_h(q), -3 * qd, -0.5)
for q, e in ec:
    tag = "EXTRAPOLATED" if q < xm.min() else "within data"
    print(f"  electron capture C_n (deep Be⁰ + e⁻ × Be⁻):    Q = {q:+.3f}, E = {e:.3f}, barrier from deep minimum {e - Edeep:.3f} eV  [{tag}]")

# ---------- figure ----------
vbm = ci["vbm"]
def both(pattern, qmap):
    dn = ks_rows(pattern, "down", qmap); up = ks_rows(pattern, "up", qmap)
    return [(q, [("down", e, o), ("up", e2, o2)]) for (q, e, o), (_, e2, o2) in zip(dn, up)]
panels = [] if a.no_ks else [
    ("Be$_{Ga}^0$ (q = 0): hole = band %d spin down (empty)" % a.band, both(a.ks_q0, lambda q: q - qd)),
    ("Be$_{Ga}^-$ (q = −1): band %d (occupied, closed shell)" % a.band, both(a.ks_qm1, lambda q: -q)),
]
n = len(panels)
fig, axs = plt.subplots(n + 1, 1, figsize=(6.2, a.ks_height * n + 4.6), sharex=True,
                        gridspec_kw=dict(height_ratios=[a.ks_height] * n + [4.4], hspace=0.14))
axs = np.atleast_1d(axs); ax = axs[-1]
for kax, (lab, rows) in zip(axs[:-1], panels):
    kax.axhspan(-5, 0, color="#4c72b0", alpha=0.2, lw=0); kax.axhspan(Eg, 10, color="#c44e52", alpha=0.2, lw=0)
    allE = []
    HL = {"up": "#d9730d", "down": "#1b9e8a"}; OT = {"up": "#222222", "down": "#9a9a9a"}
    for q, chans in rows:
        for spn, e, o in chans:                       # spin down first, spin up on top
            for i in range(a.bands[0] - 1, min(a.bands[1], len(e))):
                hl = (i == a.band - 1); col = HL[spn] if hl else OT[spn]; filled = o[i] > 0.5
                kax.plot(q, e[i] - vbm, "o", ms=6 if hl else 3.8, mec=col, mfc=col if filled else "white", mew=1.0,
                         zorder=(3 if hl else 2) + (1 if spn == "up" else 0))
                allE.append(e[i] - vbm)
    from matplotlib.lines import Line2D
    kax.legend(handles=[Line2D([], [], ls="none", marker="o", ms=5.5, mec=HL[x], mfc=HL[x], label=f"spin {x}, band {a.band}") for x in ("up", "down")],
               fontsize=7, frameon=True, framealpha=0.85, loc="upper right", ncol=2, handletextpad=0.2, columnspacing=0.8)
    if allE: kax.set_ylim(min(allE) - 0.2, max(allE) + 0.2)
    kax.set_ylabel("KS level (eV)\nVBM = 0", fontsize=8.5); kax.set_title(lab, fontsize=8.5, loc="left")
    kax.axvline(0, color="grey", lw=0.6, ls=":")
    for sp_ in ("top", "right"): kax.spines[sp_].set_visible(False)
if a.qrange: QLO, QHI = a.qrange
else:
    QLO = min(xm.min(), x0.min()) - 0.4; QHI = max(xm.max(), x0.max()) + 0.4
xr = np.linspace(QLO, QHI, 1500)
ax.plot(xr[xr < xm.min()], mm_h(xr[xr < xm.min()]), color="black", lw=1.0, ls=":")
ax.plot(xr[xr > xm.max()], mm_h(xr[xr > xm.max()]), color="black", lw=1.0, ls=":")
xi = np.linspace(xm.min(), xm.max(), 800)
ax.plot(xi, mm(xi), color="black", lw=2, label="Be$_{Ga}^-$")
ax.plot(xm[~Sm], ym[~Sm], "o", mec="black", mfc="black", ms=4, ls="none")
ax.plot(xm[Sm], ym[Sm], "o", mec="black", mfc="white", ms=4, ls="none")
ax.plot(xr, mm_h(xr) + Eg, color="black", lw=1.4, ls="--", label="Be$_{Ga}^-$ + E$_g$")
ax.plot(xr, deep(xr), color="#d62728", lw=1.6, ls="--", label=f"Be$_{{Ga}}^0$ + e$^-$, deep (harmonic fit of Q ≤ {(a.locmax - 1) * qd:.1f})")
ax.plot(xs, yad, color="#e8912d", lw=2, label="Be$_{Ga}^0$ + e$^-$, adiabatic (DFT)")
ax.plot(x0[~S0], y0[~S0], "o", mfc="#e8912d", ms=4.5, mec="#a65e12", ls="none")
ax.plot(x0[S0], y0[S0], "o", mfc="white", ms=4.5, mec="#a65e12", ls="none")
if a.star: ax.plot(Q_sh_rel, E_sh_rel, marker="*", ms=15, mfc="#e8912d", mec="black", ls="none", label="relaxed shallow Be$^0$ (off path)")
for q, e in hc: ax.plot(q, e, "x", color="#1f5fad", ms=10, mew=2.2)
ax.annotate("deep", (xs[i_deep], yad[i_deep]), (xs[i_deep] - 0.3, yad[i_deep] - 0.35), fontsize=9, arrowprops=dict(arrowstyle="-", lw=0.6))
ax.annotate("shallow", (xs[i_sh], yad[i_sh]), (xs[i_sh] + 0.2, yad[i_sh] - 0.4), fontsize=9, arrowprops=dict(arrowstyle="-", lw=0.6))
ax.axvline(0, color="grey", lw=0.6, ls=":")
ax.set_xlim(QLO, QHI)
if a.ylim: ax.set_ylim(*a.ylim)
else: ax.set_ylim(-0.1, max(np.max(y0), Eg) + 0.6)
ax.set_xlabel("Q (amu$^{1/2}$ Å)"); ax.set_ylabel("Energy (eV)")
if hc:   # printed only, not drawn on the figure
    print(f"hole capture barrier {hc[0][1] - Eg:.3f} eV (deep branch extrapolated); "
          f"shallow to deep barrier {yad[i_top] - yad[i_sh]:.3f} eV (adiabatic)")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.plot([], [], "o", mec="0.3", mfc="0.3", ms=4.5, ls="none", label="DFT, deep (localized)")
ax.plot([], [], "o", mec="0.3", mfc="white", ms=4.5, ls="none", label="DFT, shallow (pydefect is_shallow)")
ax.legend(fontsize=7.5, frameon=False, loc="lower left")
fig.savefig(a.out, bbox_inches="tight"); print("written", a.out)
