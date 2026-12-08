#!/usr/bin/env python3
"""[plot_ks_ccd_spin.py: as plot_ks_ccd.py, plus SPIN = both in --ks: spin down drawn first (teal), spin up on top (orange),
 so the two channels coincide where the state is closed shell and separate where they split; --ks-height sets the KS panel height]
Kohn–Sham eigenvalues (top panel(s)) above the three-curve CCD (bottom) on the SAME Q axis
(Q = 0 at the minimum of the GROUND curve, as in pydefect_ccd's ccd_three_curves.pdf).

Curves (energies relative to the ground minimum):
  black  ground                      (q_g, minimum at 0)
  red    ground + E_g                (ground + e⁻ + h⁺)
  blue   excited (flipped to the common frame), minimum at "excited_min"
         GaAs (Kim-type alignment):  excited_min = E_g − E_d   (give --eds)
         other systems:              excited_min = energy of (excited + carrier) above the ground minimum (give --excited-min)
  blue–black crossing = capture into the ground state; red–blue crossing = capture of the opposite carrier.

GaAs (unchanged usage):
  python plot_ks_ccd.py --qm1-curve scan_b435_smooth/potential_curve_qm1.json \
      --disp09 ../Si_Ga1_0_-1_dscf_ispin1/q_-1/disp_0.9 --label "band 435, smoothed" --out ks_ccd_b435_smooth.pdf
NaP V_P (0/+), run in a stage dir (e.g. stage_s001): ground q_0 (V⁰), excited q_1 (V⁺ + e⁻),
  excited_min = E_g − ε(+/0) = 1.564 − 1.2055 = 0.359 eV:
  python plot_ks_ccd.py --ground-curve q_0/potential_curve.json --excited-curve q_1/potential_curve.json \
      --excited-min 0.359 --labels "V$_P^0$" "V$_P^+$ + e$^-$" "V$_P^0$ + e$^-$ + h$^+$" \
      --ks "V$_P^0$ (q = 0), spin up|q_0/disp_*|up|0|homo" --ks "V$_P^+$ (q = +1), spin up|q_1/disp_*|up|1|lumo" \
      --bands 90 98 --out ks_ccd_NaP_s001.pdf
--ks "LABEL|GLOB|SPIN|FLIP|HIGHLIGHT"  (repeatable): FLIP = 1 for the excited charge directory (Q → Q_diff − Q);
  HIGHLIGHT = homo (highest occupied band), lumo (lowest empty band) or a band index.
"""
import argparse, glob, json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from monty.json import MontyDecoder


class _Harm:
    """a (Q − Q0)² + E0 fitted here when pydefect_ccd stored no fitting_func (harmonic case)"""
    def __init__(self, Q, E):
        c2, c1, c0 = np.polyfit(Q, E, 2)
        self.a, self.Q0 = c2, -c1 / (2 * c2); self.E0 = c0 - c1 ** 2 / (4 * c2)
    def __call__(self, q):
        return self.a * (np.asarray(q) - self.Q0) ** 2 + self.E0


def dft_points(ax, Q, E, shallow, col, ms=4.5, **kw):
    """pydefect convention: filled = deep (is_shallow False), open = shallow (is_shallow True)"""
    Q, E, sh = np.asarray(Q), np.asarray(E), np.asarray(shallow, bool)
    ax.plot(Q[~sh], E[~sh], "o", mec=col, mfc=col, ms=ms, ls="none", **kw)
    ax.plot(Q[sh], E[sh], "o", mec=col, mfc="white", ms=ms, ls="none", **kw)


def seg_plot(ax, xs, ys, lo, hi, **kw):
    """solid inside the Q range of the fitted DFT points [lo, hi], dashed outside (extrapolation)"""
    xs, ys = np.asarray(xs), np.asarray(ys); inn = (xs >= lo - 1e-9) & (xs <= hi + 1e-9)
    lab = kw.pop("label", None)
    ax.plot(np.where(inn, xs, np.nan), ys, ls="-", label=lab, **kw)
    ax.plot(np.where(~inn, xs, np.nan), ys, ls="--", **kw)


def load_curve(path):
    d = json.load(open(path))
    nmiss = sum("is_shallow" not in p or p["is_shallow"] is None for p in d["original_single_points"]["single_points"])
    if nmiss: print(f"{path}: is_shallow missing for {nmiss} points -> drawn as deep (filled)")
    f = MontyDecoder().process_decoded(d["fitting_func"]) if d.get("fitting_func") else None
    qdiff = d["spec"]["Q_diff"]
    pts = []
    for p in d["original_single_points"]["single_points"]:
        pts.append((p["spec"]["Q"], p["energy"] + p.get("ccd_correction_energy", 0.0),
                    p.get("used_for_fitting", True), bool(p.get("is_shallow") or False)))
    pts.sort()
    Q = np.array([p[0] for p in pts]); E = np.array([p[1] for p in pts])
    used = np.array([p[2] for p in pts]); shallow = np.array([p[3] for p in pts])
    if f is None:
        f = _Harm(Q[used], E[used])
        print(f"{path}: no fitting_func stored -> harmonic fitted here: Q0 = {f.Q0:.3f}, E0 = {f.E0:.4f}, a = {f.a:.4f} eV/(amu Å²)")
    c = np.median(np.asarray(f(Q[used])) - E[used])          # put DFT points on the energy scale of the fit
    if not hasattr(f, "E0") or getattr(f, "E0", None) is None:  # e.g. harmonic fit decoded without Q0/E0
        xs = np.linspace(Q.min() - 1, Q.max() + 1, 4001); ys = np.asarray(f(xs))
        try: f.E0 = float(ys.min())
        except Exception: pass
    if not hasattr(f, "E0"):
        raise SystemExit(f"cannot determine E0 of the fit in {path}")
    return f, qdiff, Q, E + c, used, shallow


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


def crossing(f1, f2, lo, hi):
    xs = np.linspace(lo, hi, 4001); d = f1(xs) - f2(xs); out = []
    for i in range(len(xs) - 1):
        if d[i] == 0 or d[i] * d[i + 1] < 0:
            x = xs[i] - d[i] * (xs[i + 1] - xs[i]) / (d[i + 1] - d[i]); out.append((x, float(f1(x))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ground-curve", "--q0-curve", dest="gcurve", default="q_0/potential_curve.json")
    ap.add_argument("--excited-curve", "--qm1-curve", dest="ecurve", default="q_-1/potential_curve.json")
    ap.add_argument("--qm1-dir", default="q_-1", help="GaAs default KS panel (excited dir, flipped, HOMO)")
    ap.add_argument("--disp09", default=None, help="GaAs: directory used for disp_0.9 in the default KS panel")
    ap.add_argument("--ccd-init", default="ccd_init.json")
    ap.add_argument("--eds", nargs="+", type=float, default=[0, 0.05, 0.10, 0.15, 0.20, 0.23])
    ap.add_argument("--excited-min", nargs="+", type=float, default=None,
                    help="energy of the excited-curve minimum above the ground minimum (overrides --eds)")
    ap.add_argument("--labels", nargs=3, default=["q = 0 (d$^0$)", "q = −1 + h", "q = 0 + e + h"],
                    help="labels: ground, excited, ground + E_g")
    ap.add_argument("--ks", action="append", default=None)
    ap.add_argument("--bands", nargs=2, type=int, default=[425, 442])
    ap.add_argument("--qrange", nargs=2, type=float, default=None)
    ap.add_argument("--label", default="")
    ap.add_argument("--extra-point", action="append", default=[],
                    help='"Q|E|label": extra marker on the CCD (Q in the plotted frame before --invert-q, E relative to the ground minimum), e.g. a relaxed off-path minimum')
    ap.add_argument("--ylim", nargs=2, type=float, default=None, help="energy range of the CCD panel")
    ap.add_argument("--invert-q", action="store_true",
                    help="show Q → −Q (e.g. Demchenko-style: ground minimum at 0, the other minimum on the negative side)")
    ap.add_argument("--ks-height", type=float, default=2.2, help="height of each KS panel (inch)")
    ap.add_argument("--ground-extra", default=None,
                    help="potential_curve.json with ALL points of the ground charge (e.g. ../stage_all/q_-1/potential_curve.json): "
                         "points not in --ground-curve are drawn as open grey circles (DFT, not fitted)")
    ap.add_argument("--excited-tags", nargs="+", default=None, help="names for the --excited-min values, e.g. 'host CBM' 'supercell CBM'")
    ap.add_argument("--out", default="ks_ccd.pdf")
    a = ap.parse_args()

    ci = json.load(open(a.ccd_init)); vbm, cbm = ci["vbm"], ci["cbm"]; Eg = cbm - vbm
    f0, qd0, Q0, E0p, u0, s0 = load_curve(a.gcurve)
    f1, qdiff, Q1, E1p, u1, s1 = load_curve(a.ecurve)
    g = lambda q: np.asarray(f0(q)) - f0.E0
    b = lambda q: np.asarray(f1(qdiff - np.asarray(q))) - f1.E0
    Qb = qdiff - Q1
    mins = a.excited_min if a.excited_min else [Eg - ed for ed in a.eds]
    tags = [f"E$_{{exc}}$ = {m:.3f} eV" for m in mins] if a.excited_min else [f"E$_d$ = {ed:.2f}" for ed in a.eds]
    if a.excited_tags: tags = [f"{t}, {g}" for t, g in zip(a.excited_tags, tags)]

    # KS panel specs
    specs = []
    if a.ks and a.disp09:      # GaAs: keep the default DX⁻ panel (with the ΔSCF disp_0.9) and add the --ks panels below it
        specs.append((f"DX$^-$ (q = −1): KS eigenvalues  {a.label}", os.path.join(a.qm1_dir, "disp_*"), "up", True, "homo", a.disp09))
    if a.ks:
        for s in a.ks:
            lab, pat, spin, flip, hl = (s.split("|") + ["up", "0", "homo"])[:5]
            spin = spin.strip().lower()
            specs.append((lab, pat, spin, flip == "1", hl, None))
    else:
        specs.append((f"DX$^-$ (q = −1): KS eigenvalues  {a.label}", os.path.join(a.qm1_dir, "disp_*"), "up", True, "homo", a.disp09))
    panels = []
    for lab, pat, spin, flip, hl, d09 in specs:
        rows = []
        for d in sorted(glob.glob(pat)):
            if d.endswith("_dscfcheck"):
                continue
            dd = d09 if (d09 and os.path.basename(d) == "disp_0.9") else d
            sp = os.path.join(dd, "single_point_spec.json")
            if not os.path.isfile(sp):
                continue
            spins = ["down", "up"] if spin == "both" else [spin]
            rr = [read_eig(dd, x) for x in spins]
            if any(r is None for r in rr):
                continue
            q = json.load(open(sp))["Q"]
            rows.append(((qdiff - q) if flip else q, [(x, r[0] - vbm, r[1]) for x, r in zip(spins, rr)]))
        panels.append((lab, hl, rows, spin == "both"))

    lo_q, hi_q = a.qrange if a.qrange else (min(Q0.min(), Qb.min()) - 0.3, max(Q0.max(), Qb.max()) + 0.3)
    n = len(panels)
    fig, axs = plt.subplots(n + 1, 1, figsize=(6.4, a.ks_height * n + 4.6), sharex=True,
                            gridspec_kw=dict(height_ratios=[a.ks_height] * n + [4.6 * 0.85], hspace=0.16))
    blo, bhi = a.bands
    HL = {"up": "#d9730d", "down": "#1b9e8a"}; OTHER = {"up": "#222222", "down": "#9a9a9a"}
    for ax, (lab, hl, rows, both) in zip(axs[:-1], panels):
        ax.axhspan(-50, 0, color="#4c72b0", alpha=0.22, lw=0); ax.axhspan(Eg, 50, color="#c44e52", alpha=0.22, lw=0)
        import matplotlib.transforms as mtr
        tr = mtr.blended_transform_factory(ax.transAxes, ax.transData)
        ax.text(0.005, Eg + 0.02, "CB (host)", transform=tr, fontsize=7, color="#9c2f33", va="bottom", ha="left", zorder=1, clip_on=True)
        ax.text(0.005, -0.02, "VB", transform=tr, fontsize=7, color="#2f4f8a", va="top", ha="left", zorder=1, clip_on=True)
        allE = []
        for q, chans in rows:
            for spin, e, o in chans:                       # "down" first, "up" drawn on top
                if hl == "homo":
                    h = int(np.max(np.where(o > 0.5)[0]))
                elif hl == "lumo":
                    h = int(np.min(np.where(o < 0.5)[0]))
                else:
                    h = int(hl) - 1
                for i in range(blo - 1, min(bhi, len(e))):
                    filled = o[i] > 0.5
                    col = (HL[spin] if both else "#d9730d") if i == h else (OTHER[spin] if both else "#222222")
                    ax.plot(q, e[i], "o", ms=6.5 if i == h else 4.5, mec=col, mfc=col if filled else "white",
                            mew=1.1, zorder=(3 if i == h else 2) + (1 if spin == "up" else 0))
                    allE.append(e[i])
        if allE:
            ax.set_ylim(min(allE) - 0.15, max(allE) + 0.15)
        ax.set_ylabel("KS eigenvalue (eV)\nVBM = 0", fontsize=9)
        if both:
            ax.set_title(lab, fontsize=9, loc="left")
            from matplotlib.lines import Line2D
            hs = [Line2D([], [], ls="none", marker="o", ms=6, mec=HL[x], mfc=HL[x], label=f"spin {x}, band {hl}") for x in ("up", "down")]
            ax.legend(handles=hs, fontsize=7.5, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, handletextpad=0.2, columnspacing=0.8, borderaxespad=0.1)
        else:
            ax.set_title(lab + ("" if a.ks is None else f"  (orange = {hl})"), fontsize=9, loc="left")
        # print where the two spins of the highlighted band differ
        if both and hl not in ("homo", "lumo"):
            sp = [(q, dict((x, e[int(hl) - 1]) for x, e, o in ch)) for q, ch in rows]
            print(f"[{lab}] band {hl}: Q, E_up, E_down, up − down (eV)")
            for q, d_ in sorted(sp):
                print(f"   {q:7.3f}  {d_['up']:7.3f}  {d_['down']:7.3f}  {d_['up'] - d_['down']:+.3f}")

    ax2 = axs[-1]
    xs = np.linspace(lo_q, hi_q, 1500)
    glo, ghi = Q0[u0].min(), Q0[u0].max(); blo, bhi = Qb[u1].min(), Qb[u1].max()
    seg_plot(ax2, xs, g(xs), glo, ghi, color="black", lw=1.6, label=a.labels[0])
    seg_plot(ax2, xs, g(xs) + Eg, glo, ghi, color="#d62728", lw=1.6, label=a.labels[2])
    dft_points(ax2, Q0, E0p - f0.E0, s0, "black")
    if a.ground_extra:
        def raw(path):
            d = json.load(open(path))
            return {round(p["spec"]["Q"], 4): p["energy"] + p.get("ccd_correction_energy", 0.0) for p in d["original_single_points"]["single_points"]}
        def raw_sh(path):
            d = json.load(open(path))
            return {round(p["spec"]["Q"], 4): bool(p.get("is_shallow") or False) for p in d["original_single_points"]["single_points"]}
        rs, rx = raw(a.gcurve), raw(a.ground_extra); rxs = raw_sh(a.ground_extra)
        common = [q for q in rs if q in rx]
        off = np.median([E0p[np.argmin(abs(Q0 - q))] - rx[q] for q in common]) if common else None
        if off is None:
            print("!! --ground-extra: no common points with --ground-curve, cannot align energies")
        else:
            qe = np.array(sorted(q for q in rx if q not in rs)); ee = np.array([rx[q] + off for q in qe]) - f0.E0
            she = np.array([rxs[q] for q in qe], bool)
            dft_points(ax2, qe, ee, she, "black", zorder=5)
            dft_points(ax2, qe, ee + Eg, she, "#d62728", zorder=5)
            # real data beyond the fitted range: solid line through ALL ground points (cubic spline), only outside [glo, ghi]
            qa = np.concatenate([Q0, qe]); ea = np.concatenate([E0p - f0.E0, ee]); o = np.argsort(qa)
            from scipy.interpolate import CubicSpline
            cs = CubicSpline(qa[o], ea[o])
            for x0_, x1_ in ((qa.min(), glo), (ghi, qa.max())):
                if x1_ - x0_ > 1e-6:
                    xx = np.linspace(x0_, x1_, 200)
                    ax2.plot(xx, cs(xx), color="black", lw=1.6); ax2.plot(xx, cs(xx) + Eg, color="#d62728", lw=1.6)
            print("extra ground points (Q, E_rel):", "; ".join(f"{q:.2f}, {e:.3f}" for q, e in zip(qe, ee)))
    dft_points(ax2, Q0, E0p - f0.E0 + Eg, s0, "#d62728")
    cmap = plt.get_cmap("Blues")
    print(f"E_g = {Eg:.4f} eV, Q_diff = {qdiff:.3f}")
    print(f"ground curve at the excited geometry (E_rel of ground) = {float(g(qdiff)):.3f} eV;"
          f" excited curve at the ground geometry (E_rel of excited) = {float(b(0.0)):.3f} eV")
    print("  (crossing between the minima, 0 < Q < Q_diff, needs E_rel(ground) > excited_min; otherwise it lies at Q > Q_diff)")
    print("  excited_min  | blue–black crossing: Q, barrier from blue min | red–blue crossing: Q, barrier from red min, from blue min")
    for k, (m, tag) in enumerate(zip(mins, tags)):
        col = cmap(0.45 + 0.55 * k / max(1, len(mins) - 1))
        seg_plot(ax2, xs, b(xs) + m, blo, bhi, color=col, lw=1.4, label=f"{a.labels[1]}, {tag}")
        if k == len(mins) - 1:
            dft_points(ax2, Qb, E1p - f1.E0 + m, s1, col)
        bb = crossing(lambda x: b(x) + m, g, -qdiff, 2 * qdiff)          # also outside the two minima (inverted regime)
        rb = crossing(lambda x: g(x) + Eg, lambda x: b(x) + m, -qdiff, 2 * qdiff)
        s_bb = "; ".join(f"Q={q:.3f}, {e - m:.3f}" for q, e in bb) or "none"
        s_rb = "; ".join(f"Q={q:.3f}, {e - Eg:.3f}, {e - m:.3f}" for q, e in rb) or "none"
        for q, e in bb + rb:
            ax2.plot(q, e, "x", color=col, ms=8, mew=2)
            if not a.qrange and e < Eg + 1.1:
                lo_q, hi_q = min(lo_q, q - 0.5), max(hi_q, q + 0.5)
        print(f"  {m:8.3f}     | {s_bb:30s} | {s_rb}")
    xs = np.linspace(lo_q, hi_q, 1500)
    seg_plot(ax2, xs, g(xs), glo, ghi, color="black", lw=1.6); seg_plot(ax2, xs, g(xs) + Eg, glo, ghi, color="#d62728", lw=1.6)
    for k, m in enumerate(mins):
        seg_plot(ax2, xs, b(xs) + m, blo, bhi, color=cmap(0.45 + 0.55 * k / max(1, len(mins) - 1)), lw=1.4)
    for ep in a.extra_point:
        q_, e_, lab_ = (ep.split("|") + [""])[:3]
        ax2.plot(float(q_), float(e_), marker="*", ms=16, mfc="#d9730d", mec="black", mew=0.8, zorder=6, linestyle="none", label=lab_ or None)
    ax2.set_ylim(*(a.ylim if a.ylim else (-0.1, Eg + 1.1))); ax2.set_xlim(lo_q, hi_q)
    ax2.set_xlabel("Q (amu$^{1/2}$ Å)"); ax2.set_ylabel("Energy (eV)")
    ax2.plot([], [], color="0.3", lw=1.4, ls="-", label="through DFT data")
    ax2.plot([], [], color="0.3", lw=1.4, ls="--", label="fit extrapolated beyond the data")
    ax2.plot([], [], "o", mec="0.3", mfc="0.3", ms=5, ls="none", label="DFT, deep (localized)")
    ax2.plot([], [], "o", mec="0.3", mfc="white", ms=5, ls="none", label="DFT, shallow (pydefect is_shallow)")
    ax2.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2)
    if a.invert_q:
        from matplotlib.ticker import FuncFormatter
        ax2.invert_xaxis(); ax2.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{-x:g}" if abs(x) > 1e-9 else "0"))
    for ax in axs:
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    fig.savefig(a.out, bbox_inches="tight"); print("written", a.out)


if __name__ == "__main__":
    main()
