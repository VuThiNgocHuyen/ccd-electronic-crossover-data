#!/usr/bin/env python3
"""Find the localized defect orbital among bands LO..HI (first k-point) for one or more disp directories.

  python find_loc_band.py Si_Ga1_0_-1_sigma0.001/q_-1/disp_0.7 Si_Ga1_0_-1_sigma0.001/q_-1/disp_0.8 \
         --bands 428 445 --ion 216 [--spin up]
Prints per band: eigenvalue, occupation, participation ratio (PR: 1 = fully delocalized, small = localized),
weight on --ion (e.g. the Si atom), fraction on the 5 largest ions. Needs EIGENVAL and PROCAR.
"""
import argparse, os, re
import numpy as np


def eig(d, spin):
    L = open(os.path.join(d, "EIGENVAL")).readlines()
    ispin = int(L[0].split()[3]); nb = int(L[5].split()[2])
    rows = [L[8 + b].split() for b in range(nb)]
    ce, co = ((1, 3) if spin == "up" else (2, 4)) if ispin == 2 else (1, 2)
    return [(float(r[ce]), float(r[co])) for r in rows]


def procar(d, spin):
    lines = open(os.path.join(d, "PROCAR"), errors="ignore").readlines()
    out, nspin_blocks = {}, 0
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("# of k-points"):
            nspin_blocks += 1
            if nspin_blocks > 1 and spin == "up":
                break
        m = re.match(r"band\s+(\d+)\s", l)
        if m and (spin == "up" or nspin_blocks >= 2):
            b = int(m.group(1))
            j = i + 1
            while not lines[j].strip().startswith("ion"):
                j += 1
            w = []
            for ll in lines[j + 1:]:
                p = ll.split()
                if not p or p[0] == "tot":
                    break
                w.append(float(p[-1]))
            if b not in out:            # first k-point only
                out[b] = np.array(w)
            i = j
        i += 1
    return out


ap = argparse.ArgumentParser()
ap.add_argument("dirs", nargs="+")
ap.add_argument("--bands", nargs=2, type=int, required=True)
ap.add_argument("--ion", type=int, default=None, help="1-based ion index (e.g. the substitutional atom)")
ap.add_argument("--spin", default="both", choices=["up", "down", "both"])
a = ap.parse_args()
ispin_of = lambda d: int(open(os.path.join(d, "EIGENVAL")).readline().split()[3])
for d in a.dirs:
  spins = (["up", "down"] if ispin_of(d) == 2 else ["up"]) if a.spin == "both" else [a.spin]
  for sp in spins:
    print(f"\n== {d}  (spin {sp})")
    e = eig(d, sp)
    W = procar(d, sp) if os.path.isfile(os.path.join(d, "PROCAR")) else {}
    print("  band      E     occ     PR   w(ion)  top5")
    for b in range(a.bands[0], a.bands[1] + 1):
        w = W.get(b)
        if w is not None and w.sum() > 0:
            pr = w.sum() ** 2 / (len(w) * (w ** 2).sum())
            wi = w[a.ion - 1] / w.sum() if a.ion else float("nan")
            t5 = np.sort(w)[::-1][:5].sum() / w.sum()
        else:
            pr = wi = t5 = float("nan")
        flag = "  <-- localized" if pr < 0.3 else ""
        print(f"  {b:4d}  {e[b-1][0]:7.3f}  {e[b-1][1]:5.2f}  {pr:5.3f}  {wi:6.3f}  {t5:5.2f}{flag}")
