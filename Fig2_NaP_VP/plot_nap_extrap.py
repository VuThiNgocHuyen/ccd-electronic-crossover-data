#!/usr/bin/env python3
"""plot_nap_extrap.py: NaP V_P (+/0) three-curve CCD, adiabatic curves (solid, as on the poster) together with
extrapolated branches (dashed, same colour) and the crossings of both.

  dashed black / red : V⁰ deep branch, fitted to the localized V⁰ points only (q_0 disp ≤ --v0-max) and extrapolated
                       (red = black + E_g)                                    -> electron capture V⁺ + e⁻ → V⁰
  dashed blue        : V⁺ closed-shell branch, fitted to the spin-paired V⁺ points only (q_1 disp ≤ --vp-max, Σ|m| ≈ 0)
                       and extrapolated toward the V⁰ geometry               -> hole capture V⁰ + h⁺ → V⁺ (comparison)

Run in .../NaP/ccd_0_+1 (data are only read):
  python plot_nap_extrap.py --ground-curve stage_s001/q_0/potential_curve.json \
      --excited-curve stage_s001/q_1/potential_curve.json --ccd-init stage_s001/ccd_init.json \
      --excited-min 0.359 --v0-max 0.7 --vp-max 0.8 --out ccd_NaP_extrap.pdf

Default (--branch tangent): each dashed curve follows the solid curve up to the chosen disp
(V0: q_0 disp --v0-max, V+: q_1 disp --vp-max) and continues as its straight tangent from there.
All DFT points are kept; crossings are marked with x.
  python plot_nap_extrap.py ... --v0-max 0.6 --vp-max 0.5
"""
import argparse, json, glob, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.interpolate import CubicSpline

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"]})


SH = {}


def load(path):
    """raw DFT points (Q, E + correction) and the stored fit (or a cubic spline through the points)"""
    d = json.load(open(path))
    pts = sorted((p["spec"]["Q"], p["energy"] + p.get("ccd_correction_energy", 0.0), p.get("used_for_fitting", True),
                  bool(p.get("is_shallow") or False)) for p in d["original_single_points"]["single_points"])
    Q = np.array([p[0] for p in pts]); E = np.array([p[1] for p in pts]); used = np.array([p[2] for p in pts])
    SH[path] = np.array([p[3] for p in pts], bool)
    print(f"{path}: {SH[path].sum()} of {len(pts)} points is_shallow (drawn open)")
    f = None
    if d.get("fitting_func"):
        try:
            from monty.json import MontyDecoder
            f0 = MontyDecoder().process_decoded(d["fitting_func"])
            c = np.median(np.asarray(f0(Q[used])) - E[used])      # bring the fit onto the raw energy scale
            f = lambda q, f0=f0, c=c: np.asarray(f0(q)) - c
        except Exception as e:
            print(f"{path}: stored fit not readable ({e}); cubic spline through the points is used")
    if f is None:
        cs = CubicSpline(Q[used], E[used]); f = lambda q: cs(q)
    return Q, E, f, d["spec"]["Q_diff"]


def loocv(Q, E, deg):
    r = []
    for i in range(len(Q)):
        m = np.ones(len(Q), bool); m[i] = False
        r.append(np.polyval(np.polyfit(Q[m], E[m], deg), Q[i]) - E[i])
    return float(np.sqrt(np.mean(np.square(r))))


def fit_branch(name, Q, E, deg, mode="linear"):
    print(f"{name}: {len(Q)} points, Q = {Q.min():.2f} … {Q.max():.2f}")
    for k in (2, 3, 4):
        if len(Q) >= k + 3:
            print(f"   degree {k}: LOOCV RMSE = {1000 * loocv(Q, E, k):6.1f} meV" + ("   <- used" if k == deg else ""))
    c = np.polyfit(Q, E, deg); dc = np.polyder(c); lo, hi = Q.min(), Q.max()
    if mode == "poly":                       # keep the polynomial beyond the data (harmonic keeps curving up)
        return lambda q: np.polyval(c, q)
    def f(q):                                # inside the data: polynomial; outside: straight line with the end slope
        q = np.asarray(q, float)
        y = np.polyval(c, np.clip(q, lo, hi))
        y = np.where(q > hi, np.polyval(c, hi) + np.polyval(dc, hi) * (q - hi), y)
        return np.where(q < lo, np.polyval(c, lo) + np.polyval(dc, lo) * (q - lo), y)
    return f


def tangent_branch(f, qe, Q=None, nlin=1):
    """f itself up to qe, then a straight line from (qe, f(qe)) for q > qe (curve's own frame).
    nlin = 1: slope = tangent of f at qe; nlin > 1: slope of the least-squares line through the last nlin DFT points <= qe"""
    y = float(f(qe))
    if nlin > 1 and Q is not None:
        qs = np.sort(Q[Q <= qe + 1e-6])[-nlin:]; k = float(np.polyfit(qs, f(qs), 1)[0])
        print(f"   straight from Q = {qe:.3f}: slope {k:.4f} eV/(amu^1/2 A) (line through the last {len(qs)} points, Q = {qs.min():.2f} ... {qs.max():.2f})")
    else:
        h = 1e-3; k = float((f(qe + h) - f(qe - h)) / (2 * h))
        print(f"   tangent at Q = {qe:.3f}: slope {k:.4f} eV/(amu^1/2 A)")
    return lambda q: np.where(np.asarray(q, float) > qe, y + k * (np.asarray(q, float) - qe), f(np.asarray(q, float)))


def crossings(f1, f2, lo, hi):
    xs = np.linspace(lo, hi, 8001); d = f1(xs) - f2(xs); out = []
    for i in range(len(xs) - 1):
        if d[i] == 0 or d[i] * d[i + 1] < 0:
            x = xs[i] - d[i] * (xs[i + 1] - xs[i]) / (d[i + 1] - d[i]); out.append((x, float(f1(x))))
    return out


def read_eig(d, spin):
    ev = os.path.join(d, "EIGENVAL")
    if os.path.isfile(ev):
        L = open(ev).readlines()
        ispin = int(L[0].split()[3]); nb = int(L[5].split()[2])
        rows = [L[8 + b].split() for b in range(nb)]
        ce, co = ((1, 3) if spin == "up" else (2, 4)) if ispin == 2 else (1, 2)
        return np.array([float(r[ce]) for r in rows]), np.array([float(r[co]) for r in rows])
    oc = next((os.path.join(d, n) for n in ("OUTCAR-finish", "OUTCAR") if os.path.isfile(os.path.join(d, n))), None)
    if oc is None:
        return None
    lines = open(oc, errors="ignore").read().splitlines()
    start = max(i for i, l in enumerate(lines) if "E-fermi" in l)
    want, comp, eig, occ = (1 if spin == "up" else 2), 1, [], []
    for i in range(start, len(lines)):
        l = lines[i].strip()
        if l.startswith("spin component"):
            comp = int(l.split()[2])
        if l.startswith("k-point") and l.split()[1] == "1" and comp == want:
            j = i + 2
            while j < len(lines) and lines[j].strip():
                p = lines[j].split(); eig.append(float(p[1])); occ.append(float(p[2])); j += 1
            break
    occ = np.array(occ)
    if occ.max() > 1.5:
        occ = occ / 2.0
    return np.array(eig), occ


def lowest(cr):
    return min(cr, key=lambda t: t[1]) if cr else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ground-curve", default="stage_s001/q_0/potential_curve.json")
    ap.add_argument("--excited-curve", default="stage_s001/q_1/potential_curve.json")
    ap.add_argument("--ccd-init", default="stage_s001/ccd_init.json")
    ap.add_argument("--excited-min", type=float, default=0.359)
    ap.add_argument("--v0-max", type=float, default=0.7, help="V⁰ points with q_0 disp ≤ this are localized (PR ≤ 0.13)")
    ap.add_argument("--vp-max", type=float, default=0.8, help="V⁺ points with q_1 disp ≤ this are spin paired (Σ|m| ≤ 0.007)")
    ap.add_argument("--deg", type=int, default=2, help="polynomial degree of the extrapolated branches (2 = harmonic)")
    ap.add_argument("--vp-deg", type=int, default=None, help="degree for the V⁺ branch only (default --deg)")
    ap.add_argument("--branch", choices=["tangent", "fit"], default="tangent",
                    help="tangent: the solid curve up to disp = --v0-max / --vp-max, then its straight tangent (default); "
                         "fit: polynomial fit of the points up to that disp (--deg, --extrap)")
    ap.add_argument("--nlin", type=int, default=3,
                    help="slope of the straight part = line through the last nlin points up to the chosen disp (1 = tangent of the solid curve)")
    ap.add_argument("--extrap", choices=["linear", "poly"], default="linear",
                    help="beyond the fitted points: straight line with the end slope (as Kumagai 2023 Fig. b) or the polynomial itself")
    ap.add_argument("--hide-unused", action="store_true", help="do not draw the DFT points that are not used in the dashed fits")
    ap.add_argument("--hole-from", choices=["adiabatic", "extrap"], default="adiabatic",
                    help="which hole capture crossing gets the star (default: spin-polarized adiabatic curve)")
    ap.add_argument("--ylim", nargs=2, type=float, default=[-0.1, 2.7])
    ap.add_argument("--ground-flags", default=None, help="take is_shallow of the ground points from this potential_curve.json (e.g. Va_P1_0_1/q_0/...)")
    ap.add_argument("--excited-flags", default=None, help="same for the excited points")
    ap.add_argument("--ks", action="append", default=[],
                    help='KS panel above the CCD (repeatable): "LABEL|GLOB|SPIN|FLIP|BAND", SPIN up/down/both, FLIP 1 for q_1 (Q -> Q_diff - Q)')
    ap.add_argument("--bands", nargs=2, type=int, default=[90, 98])
    ap.add_argument("--ks-height", type=float, default=1.9)
    ap.add_argument("--no-marks", action="store_true", help="no vertical lines where the straight parts start")
    ap.add_argument("--out", default="ccd_NaP_extrap.pdf")
    a = ap.parse_args()

    ci = json.load(open(a.ccd_init)); Eg = ci["cbm"] - ci["vbm"]
    Q0, E0, f0, qd = load(a.ground_curve)          # V⁰, Q = 0 at the V⁰ minimum
    Q1, E1, f1, _ = load(a.excited_curve)          # V⁺, own frame (Q = 0 at the V⁺ minimum); plotted at qd − Q
    m = a.excited_min

    # energy zero of each charge state: minimum of its adiabatic curve
    xs0 = np.linspace(Q0.min(), Q0.max(), 4001); z0 = float(np.min(f0(xs0)))
    xs1 = np.linspace(Q1.min(), Q1.max(), 4001); z1 = float(np.min(f1(xs1)))
    g = lambda q: f0(np.asarray(q)) - z0                      # black
    b = lambda q: f1(qd - np.asarray(q)) - z1 + m             # blue

    sel0 = Q0 <= a.v0_max * qd + 1e-6
    sel1 = Q1 <= a.vp_max * qd + 1e-6
    if a.branch == "tangent":
        print(f"V0: solid curve up to q_0 disp {a.v0_max}, then straight"); p0 = tangent_branch(f0, a.v0_max * qd, Q0, a.nlin)
        print(f"V+: solid curve up to q_1 disp {a.vp_max}, then straight"); p1 = tangent_branch(f1, a.vp_max * qd, Q1, a.nlin)
    else:
        p0 = fit_branch(f"V0 deep branch (q_0 disp <= {a.v0_max})", Q0[sel0], E0[sel0], a.deg, a.extrap)
        p1 = fit_branch(f"V+ closed-shell branch (q_1 disp <= {a.vp_max})", Q1[sel1], E1[sel1], a.vp_deg or a.deg, a.extrap)
    gx = lambda q: p0(np.asarray(q)) - z0
    bx = lambda q: p1(qd - np.asarray(q)) - z1 + m

    lo, hi = min(Q0.min(), qd - Q1.max()) - 0.4, max(Q0.max(), qd - Q1.min()) + 0.4
    mid = 0.5 * qd
    # hole capture: red (V⁰ + e⁻ + h⁺) × blue (V⁺ + e⁻), near the V⁰ geometry; barrier from the red minimum (E_g)
    h_ad = lowest(crossings(lambda q: g(q) + Eg, b, lo - 2, mid))
    h_ex = lowest(crossings(lambda q: g(q) + Eg, bx, lo - 2, mid))
    # electron capture: blue (V⁺ + e⁻) × black (V⁰), near the V⁺ geometry; barrier from the blue minimum (m)
    e_ad = lowest(crossings(b, g, mid, hi + 3))
    e_ex = lowest(crossings(b, gx, mid, hi + 3))
    hi = max(hi, *(c[0] + 0.4 for c in (e_ad, e_ex) if c))
    xs = np.linspace(lo, hi, 2000)

    ci_vbm = ci["vbm"]
    panels = []
    for spec in a.ks:
        lab, pat, spin, flip, hl = (spec.split("|") + ["both", "0", "94"])[:5]
        rows = []
        for d in sorted(glob.glob(pat)):
            sp = os.path.join(d, "single_point_spec.json")
            if not os.path.isfile(sp):
                continue
            spins = ["down", "up"] if spin == "both" else [spin]
            rr = [read_eig(d, x) for x in spins]
            if any(r is None for r in rr):
                continue
            q = json.load(open(sp))["Q"]
            rows.append(((qd - q) if flip == "1" else q, [(x, r[0] - ci_vbm, r[1]) for x, r in zip(spins, rr)]))
        print(f"KS panel '{lab}': {len(rows)} points")
        panels.append((lab, int(hl), rows, spin == "both"))
    n = len(panels)
    fig, axs = plt.subplots(n + 1, 1, figsize=(6.4, a.ks_height * n + 4.6), sharex=True, squeeze=False,
                            gridspec_kw=dict(height_ratios=[a.ks_height] * n + [4.6 * 0.85], hspace=0.16))
    axs = axs[:, 0]; ax = axs[-1]
    BL, RD, BU = "black", "#d62728", "#4a90c8"
    HL = {"up": "#d9730d", "down": "#1b9e8a"}; OTHER = {"up": "#222222", "down": "#9a9a9a"}
    import matplotlib.transforms as mtr
    for axk, (lab, hl, rows, both) in zip(axs[:-1], panels):
        axk.axhspan(-50, 0, color="#4c72b0", alpha=0.22, lw=0); axk.axhspan(Eg, 50, color="#c44e52", alpha=0.22, lw=0)
        tr = mtr.blended_transform_factory(axk.transAxes, axk.transData)
        axk.text(0.005, Eg + 0.02, "CB (host)", transform=tr, fontsize=7, color="#9c2f33", va="bottom", ha="left", clip_on=True)
        axk.text(0.005, -0.02, "VB", transform=tr, fontsize=7, color="#2f4f8a", va="top", ha="left", clip_on=True)
        allE = []
        for q, chans in rows:
            for spn, e, o in chans:
                for i in range(a.bands[0] - 1, min(a.bands[1], len(e))):
                    on = i == hl - 1
                    col = (HL[spn] if both else "#d9730d") if on else (OTHER[spn] if both else "#222222")
                    axk.plot(q, e[i], "o", ms=6.5 if on else 4.5, mec=col, mfc=col if o[i] > 0.5 else "white",
                             mew=1.1, zorder=(3 if on else 2) + (1 if spn == "up" else 0))
                    allE.append(e[i])
        if allE:
            axk.set_ylim(min(allE) - 0.15, max(allE) + 0.15)
        axk.set_ylabel("KS eigenvalue (eV)\nVBM = 0", fontsize=9)
        axk.set_title(lab, fontsize=9, loc="left")
        hs_ = [Line2D([], [], ls="none", marker="o", ms=6, mec=HL[x], mfc=HL[x], label=f"spin {x}, band {hl}") for x in ("up", "down")]
        hs_.append(Line2D([], [], ls="none", marker="o", ms=6, mec="0.3", mfc="white", label="empty"))
        axk.legend(handles=hs_, fontsize=7.5, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3,
                   handletextpad=0.2, columnspacing=0.8, borderaxespad=0.1)
        for s_ in ("top", "right"): axk.spines[s_].set_visible(False)
    if a.branch == "tangent" and not a.no_marks:
        for axk in axs:
            for qv, col in ((a.v0_max * qd, BL), (qd - a.vp_max * qd, BU)):
                axk.axvline(qv, color=col, lw=0.8, ls=":", alpha=0.7, zorder=1)
    ax.plot(xs, g(xs), color=BL, lw=1.6); ax.plot(xs, g(xs) + Eg, color=RD, lw=1.6); ax.plot(xs, b(xs), color=BU, lw=1.6)
    ax.plot(xs, gx(xs), color=BL, lw=1.6, ls=(0, (4, 3))); ax.plot(xs, gx(xs) + Eg, color=RD, lw=1.6, ls="--")
    ax.plot(xs, bx(xs), color=BU, lw=1.6, ls="--")
    # DFT points: filled = used for the dashed fit, open = not used
    def flags_from(path, Q):
        """is_shallow taken from another potential_curve.json (same single points), matched by Q"""
        d = json.load(open(path))
        m = {round(p["spec"]["Q"], 3): bool(p.get("is_shallow") or False) for p in d["original_single_points"]["single_points"]}
        out = np.array([m.get(round(q, 3), False) for q in Q], bool)
        print(f"is_shallow from {path}: {out.sum()} of {len(Q)} points shallow at Q =", ", ".join(f"{q:.2f}" for q in Q[out]))
        return out
    S0 = flags_from(a.ground_flags, Q0) if a.ground_flags else SH[a.ground_curve]
    S1 = flags_from(a.excited_flags, Q1) if a.excited_flags else SH[a.excited_curve]
    for Q, E, z, sh, sel, col, shl in ((Q0, E0, z0, 0.0, sel0, BL, S0), (Q0, E0, z0, Eg, sel0, RD, S0),
                                       (qd - Q1, E1, z1, m, sel1, BU, S1)):
        keep = np.ones(len(Q), bool) if not a.hide_unused else sel
        for msk, fill in ((keep & ~shl, col), (keep & shl, "white")):      # pydefect: filled = deep, open = shallow
            ax.plot(Q[msk], E[msk] - z + sh, "o", ms=4.8, mec=col, mfc=fill, zorder=4, ls="none")

    for c in (h_ad, h_ex, e_ad, e_ex):
        if c: ax.plot(*c, "x", color=BU, ms=9, mew=2.2, zorder=7)
    if h_ex: ax.annotate("hole capture", h_ex, xytext=(6, 10), textcoords="offset points", fontsize=8.5, color="0.15")
    if e_ex: ax.annotate("electron capture", e_ex, xytext=(-6, 14), textcoords="offset points", fontsize=8.5, color="0.15", ha="right")

    for axk in axs: axk.set_xlim(lo, hi)
    ax.set_ylim(*a.ylim)
    ax.set_xlabel("Q (amu$^{1/2}$ Å)"); ax.set_ylabel("Energy (eV)")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    hs = [Line2D([], [], color=BL, lw=1.6, label="V$_P^0$"),
          Line2D([], [], color=RD, lw=1.6, label="V$_P^0$ + e$^-$ + h$^+$"),
          Line2D([], [], color=BU, lw=1.6, label=f"V$_P^+$ + e$^-$ (E$_{{exc}}$ = {m:.3f} eV)"),
          Line2D([], [], color="0.3", lw=1.6, label="all points (adiabatic, as on the poster)"),
          Line2D([], [], color="0.3", lw=1.6, ls="--",
                 label=(f"straight from V$^0$ disp {a.v0_max}, V$^+$ disp {a.vp_max}" if a.branch == "tangent" else "fit, extrapolated")),
          Line2D([], [], ls="none", marker="x", color=BU, ms=8, mew=2, label="crossing"),
          Line2D([], [], ls="none", marker="o", ms=6, mec="0.3", mfc="0.3", label="DFT, deep (localized)"),
          Line2D([], [], ls="none", marker="o", ms=6, mec="0.3", mfc="white", label="DFT, shallow (pydefect is_shallow)")]
    ax.legend(handles=hs, fontsize=7.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    fig.savefig(a.out, bbox_inches="tight"); fig.savefig(a.out.rsplit(".", 1)[0] + ".png", dpi=300, bbox_inches="tight")

    print(f"\nE_g = {Eg:.4f} eV, Q_diff = {qd:.3f}, E_exc = {m:.3f} eV")
    print("process            curve                          Q (amu½ Å)   barrier (eV)")
    for lab, c, ref in (("hole capture", h_ad, Eg), ("hole capture", h_ex, Eg), ("electron capture", e_ad, m), ("electron capture", e_ex, m)):
        kind = "adiabatic (solid)" if c in (h_ad, e_ad) else "extrapolated (dashed)"
        print(f"{lab:18s} {kind:30s} " + (f"{c[0]:8.3f}   {c[1] - ref:10.3f}" if c else "   no crossing"))
    print("(hole capture barrier from the red minimum E_g, electron capture barrier from the blue minimum E_exc)")
    print("written", a.out)


if __name__ == "__main__":
    main()
