#!/usr/bin/env python3
"""Check ΔSCF single points and compare them with the adiabatic (aufbau) points along the CCD line.

Usage (from .../ccd333):
  python check_dscf.py --adiabatic Si_Ga1_0_-1_sigma0.001/q_-1 --dscf Si_Ga1_0_-1_dscf/q_-1 \
                       --other Si_Ga1_0_-1_sigma0.001/q_0 --band 433 --spin up --out dscf_check_GaAs.pdf
Prints, per point: convergence, energy, occupation of --band, gap to the next band, localization (PROCAR),
and E(q) - E(other charge, same geometry). Writes a 2-panel figure:
  (a) total energy of the localized charge state vs Q: adiabatic (filled) and ΔSCF (open)
  (b) E(q) - E(other) at the same geometry: constant on the collapsed (band-edge) branch, varying on the localized one.
Notes: Q is read from single_point_spec.json. For the other charge state the ratio r' maps to r = 1 - r'
       (its disp_0.0 is the other equilibrium geometry). Charge corrections are NOT included (diagnostic plot);
       the final CCD and capture coefficient come from pydefect_ccd.
"""
import argparse, glob, json, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def outcar(d):
    for n in ("OUTCAR-finish", "OUTCAR"):
        p = os.path.join(d, n)
        if os.path.isfile(p):
            return p
    return None


def read_point(d, band, spin, need_spec=True):
    o = outcar(d)
    sp = os.path.join(d, "single_point_spec.json")
    if o is None or (need_spec and not os.path.isfile(sp)):
        return None
    spec = json.load(open(sp)) if os.path.isfile(sp) else {"Q": float("nan"), "disp_ratio": float("nan")}
    txt = open(o, errors="ignore").read()
    m = re.findall(r"free  energy   TOTEN\s*=\s*([-\d.]+)", txt)
    if not m:
        return None
    nelm = re.search(r"NELM\s*=\s*(\d+)", txt)
    nsteps = -1                                               # -1 = OSZICAR not found
    osz = os.path.join(d, "OSZICAR")
    if os.path.isfile(osz):
        nsteps = sum(1 for l in open(osz) if re.match(r"^\s*[A-Z]{2,3}\s*:\s+\d+", l))
    conv = "EDIFF is reached" in txt
    mag = re.findall(r"number of electron\s+[-\d.]+\s+magnetization\s+([-\d.]+)", txt)
    res = dict(dir=d, Q=spec["Q"], r=spec["disp_ratio"], E=float(m[-1]),
               conv=conv, nsteps=nsteps, nelm=int(nelm.group(1)) if nelm else None,
               mag=float(mag[-1]) if mag else float("nan"))
    ev = os.path.join(d, "EIGENVAL")
    if band and os.path.isfile(ev):
        L = open(ev).readlines(); ispin = int(L[0].split()[3]); nb = int(L[5].split()[2])
        rows = [L[8 + b].split() for b in range(nb)]
        ce, co = ((1, 3) if spin == "up" else (2, 4)) if ispin == 2 else (1, 2)
        res["e_b"] = float(rows[band - 1][ce]); res["occ_b"] = float(rows[band - 1][co])
        res["e_next"] = float(rows[band][ce]); res["e_prev"] = float(rows[band - 2][ce])
    pc = os.path.join(d, "PROCAR")
    if band and os.path.isfile(pc):
        res.update(procar_weight(pc, band, spin))
    return res


def procar_weight(path, band, spin):
    """Weight of `band` (first k-point, chosen spin) on the most important ions; IPR-like localization."""
    with open(path, errors="ignore") as f:
        lines = f.readlines()
    hdr = [i for i, l in enumerate(lines) if l.startswith("band") and re.match(r"band\s+%d\s" % band, l)]
    if not hdr:
        return {}
    i = hdr[0] if spin == "up" or len(hdr) == 1 else hdr[len(hdr) // 2]
    j = i + 1
    while j < len(lines) and not lines[j].strip().startswith("ion"):
        j += 1
    w = []
    for l in lines[j + 1:]:
        p = l.split()
        if not p or p[0] == "tot":
            break
        w.append(float(p[-1]))
    w = np.array(w)
    if w.sum() <= 0:
        return {}
    top = np.argsort(w)[::-1][:5]
    return dict(top_ions=[(int(t) + 1, round(float(w[t]), 3)) for t in top[:3]],
                frac_top5=float(w[top].sum() / w.sum()),
                pr=float(w.sum() ** 2 / (len(w) * (w ** 2).sum())))   # 1 = fully delocalized, ~1/N = one ion


def load(pattern_dir, band, spin):
    out = []
    for d in sorted(glob.glob(os.path.join(pattern_dir, "disp_*"))):
        if d.endswith("_dscfcheck"):
            continue
        p = read_point(d, band, spin)
        if p:
            out.append(p)
    return sorted(out, key=lambda x: x["Q"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--adiabatic", required=True)
    ap.add_argument("--dscf", required=True)
    ap.add_argument("--other", required=True, help="other charge state (e.g. q_0) of the same CCD")
    ap.add_argument("--band", type=int, required=True)
    ap.add_argument("--spin", default="up", choices=["up", "down"])
    ap.add_argument("--out", default="dscf_check.pdf")
    a = ap.parse_args()

    ad, ds = load(a.adiabatic, a.band, a.spin), load(a.dscf, a.band, a.spin)
    oth = load(a.other, None, a.spin)
    qdiff = max(abs(p["Q"] / p["r"]) for p in ad if abs(p["r"]) > 1e-6)
    E_other = {round(1.0 - p["r"], 3): p["E"] for p in oth}          # map to this charge's ratio
    Emin = min(p["E"] for p in ad + ds)

    chk = os.path.join(a.dscf, [x for x in os.listdir(a.dscf) if x.endswith("_dscfcheck")][0]) \
        if any(x.endswith("_dscfcheck") for x in os.listdir(a.dscf)) else None
    if chk:
        c = read_point(chk, a.band, a.spin, need_spec=False)
        src = os.path.join(a.adiabatic, os.path.basename(chk).replace("_dscfcheck", ""))
        s = read_point(src, a.band, a.spin)
        if c and s:
            print(f"VALIDATION {os.path.basename(chk)}: E_dscf - E_adiabatic = {1000*(c['E']-s['E']):+.2f} meV "
                  f"(should be within ±2 meV); converged={c['conv']}")
        else:
            print("VALIDATION: missing output in", chk, "or", src)

    def show(tag, pts):
        print(f"\n[{tag}]  r     Q      E-Emin  conv steps  occ{a.band}  E{a.band}  gap(next) gap(prev)  dE(other)  PR   top5  top ions")
        for p in pts:
            dEo = p["E"] - E_other[round(p["r"], 3)] if round(p["r"], 3) in E_other else float("nan")
            p["dEo"] = dEo
            print(f"  {p['r']:5.2f} {p['Q']:6.3f} {p['E']-Emin:7.3f}  {str(p['conv'])[0]}  {p['nsteps']:4d}  "
                  f"{p.get('occ_b', float('nan')):5.2f} {p.get('e_b', float('nan')):6.3f}  "
                  f"{p.get('e_next', float('nan'))-p.get('e_b', float('nan')):7.3f}  {p.get('e_b', float('nan'))-p.get('e_prev', float('nan')):7.3f}  "
                  f"{dEo:9.3f}  {p.get('pr', float('nan')):.3f} {p.get('frac_top5', float('nan')):.2f}  {p.get('top_ions', '')}")
    show("adiabatic", ad); show("ΔSCF", ds)
    bad = [p for p in ds if not p["conv"] or p.get("occ_b", 1) < 0.9]
    if bad:
        print("\nWARNING: not converged or band not occupied:", [os.path.basename(p["dir"]) for p in bad])

    INK, ACC = "#222222", "#d9730d"
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 4.2))
    a1.plot([p["Q"] for p in ad], [p["E"] - Emin for p in ad], "o", color=INK, label="adiabatic (aufbau)")
    a1.plot([p["Q"] for p in ds], [p["E"] - Emin for p in ds], "o", mfc="white", mec=ACC, mew=1.5, label="ΔSCF")
    a1.set_xlabel("Q (amu$^{1/2}$ Å)"); a1.set_ylabel("E − E$_{min}$ (eV)"); a1.legend(frameon=False)
    a1.set_title("(a) localized charge state", loc="left", fontsize=10)
    a2.plot([p["Q"] for p in ad], [p["dEo"] for p in ad], "o", color=INK, label="adiabatic")
    a2.plot([p["Q"] for p in ds], [p["dEo"] for p in ds], "o", mfc="white", mec=ACC, mew=1.5, label="ΔSCF")
    a2.set_xlabel("Q (amu$^{1/2}$ Å)"); a2.set_ylabel("E(q) − E(other q), same geometry (eV)")
    a2.set_title("(b) constant = band-edge branch", loc="left", fontsize=10); a2.legend(frameon=False)
    for ax in (a1, a2):
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    fig.tight_layout(); fig.savefig(a.out, dpi=200); print("\nwritten", a.out, f"(Q_diff = {qdiff:.3f})")


if __name__ == "__main__":
    main()
