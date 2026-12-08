#!/usr/bin/env python3
"""fix_ccd_inputs.py: repair the input files of CCD points whose INCAR/POSCAR were rewritten by a later
`pydefect_ccd make-ccd-dirs` (Be_Ga 2026-11-06), so that every directory again describes the run it holds.

Finished points (OUTCAR-finish or OUTCAR present):
  * INCAR: back up the current file as INCAR.makeccd_1106, then set ISMEAR, SIGMA, ISPIN, NUPDOWN to the values
    READ FROM THE OUTCAR of that run (so INCAR = what was actually run); other tags are compared with the OUTCAR
    and differences are reported.
  * POSCAR: if it differs from POSCAR-orig (the input copied by custodian at run time), back it up as
    POSCAR.makeccd_1106 and restore POSCAR-orig.
Points listed with --rerun (to be run again):
  * the whole directory is moved to <q>_s010/<disp> (kept, outside the disp_* glob) and a clean directory is
    made with POSCAR, KPOINTS, POTCAR, prior_info.yaml, single_point_spec.json, run script and an INCAR with
    ISMEAR 0, SIGMA 0.01, ISPIN 2 (+ NUPDOWN 1 for --odd charge dirs), ISTART 0.

  python fix_ccd_inputs.py --dry-run                     # report only, change nothing
  python fix_ccd_inputs.py --rerun q_0/disp_1.3 q_0/disp_1.4 q_0/disp_1.6 q_0/disp_1.8 q_-1/disp_-0.6
"""
import argparse, glob, os, re, shutil, filecmp

ap = argparse.ArgumentParser()
ap.add_argument("--dirs", default="q_0/disp_* q_-1/disp_*")
ap.add_argument("--odd", default="q_0", help="charge dir with an odd electron count (NUPDOWN = 1)")
ap.add_argument("--rerun", nargs="*", default=[])
ap.add_argument("--dry-run", action="store_true")
a = ap.parse_args()
DRY = a.dry_run
TAG = ".makeccd_1106"


def outcar(d):
    for f in ("OUTCAR-finish", "OUTCAR"):
        p = os.path.join(d, f)
        if os.path.isfile(p) and os.path.getsize(p) > 0:
            return p
    return None


def read_outcar(p):
    t = open(p, errors="ignore").read(400000)        # parameter block is at the top
    def f(pat, cast=float):
        m = re.search(pat, t)
        return cast(m.group(1)) if m else None
    return {"ISPIN": f(r"ISPIN\s*=\s*(\d+)", int), "ISMEAR": f(r"ISMEAR\s*=\s*(-?\d+)", int),
            "SIGMA": f(r"SIGMA\s*=\s*([\d.]+)"), "NUPDOWN": f(r"NUPDOWN\s*=\s*(-?[\d.]+)"),
            "ENCUT": f(r"ENCUT\s*=\s*([\d.]+)"), "AEXX": f(r"AEXX\s*=\s*([\d.]+)"),
            "HFSCREEN": f(r"HFSCREEN\s*=\s*([\d.]+)"), "NSW": f(r"NSW\s*=\s*(\d+)", int),
            "MAG": [float(x) for x in re.findall(r"number of electron\s+[\d.]+\s+magnetization\s+(-?[\d.]+)", open(p, errors="ignore").read())][-1:] or None}


def read_incar(p):
    out = {}
    for line in open(p):
        line = line.split("#")[0].split("!")[0]
        for part in line.split(";"):
            if "=" in part:
                k, v = part.split("=", 1); out[k.strip().upper()] = v.strip()
    return out


def write_incar(p, set_tags, remove=()):
    keys = list(set_tags) + list(remove)
    keep = [l for l in open(p).read().splitlines()
            if not re.match(r"\s*(" + "|".join(keys) + r")\s*=", l, re.I)]
    keep += [f"{k} = {v}" for k, v in set_tags.items()]
    if not DRY:
        open(p, "w").write("\n".join(keep) + "\n")


def num(x):
    try: return float(str(x).split()[0])
    except Exception: return None


def act(msg):
    print(("  [dry] " if DRY else "  ") + msg)


rerun = {os.path.normpath(r) for r in a.rerun}
dirs = sorted(d for pat in a.dirs.split() for d in glob.glob(pat) if os.path.isdir(d))
print(f"{len(dirs)} directories; rerun: {sorted(rerun) or 'none'}")

for d in dirs:
    dn = os.path.normpath(d); odd = dn.split(os.sep)[0] == a.odd
    inc = os.path.join(d, "INCAR")
    print(f"== {dn}")
    if dn in rerun:
        q, disp = dn.split(os.sep)[0], os.path.basename(dn)
        keep = os.path.join(q + "_s010", disp)
        act(f"move {dn} -> {keep} (kept), make a clean {dn}")
        if not DRY:
            os.makedirs(q + "_s010", exist_ok=True)
            shutil.move(dn, keep); os.makedirs(dn)
            src_pos = os.path.join(keep, "POSCAR-orig") if os.path.isfile(os.path.join(keep, "POSCAR-orig")) else os.path.join(keep, "POSCAR")
            shutil.copy(src_pos, os.path.join(dn, "POSCAR"))
            for f in ("KPOINTS", "POTCAR", "prior_info.yaml", "single_point_spec.json", "run_vasp_CA001.sh", "INCAR"):
                if os.path.isfile(os.path.join(keep, f)):
                    shutil.copy(os.path.join(keep, f), dn)
        tags = {"ISMEAR": "0", "SIGMA": "0.01", "ISPIN": "2", "ISTART": "0"}
        if odd: tags["NUPDOWN"] = "1"
        write_incar(os.path.join(dn if not DRY else d, "INCAR"), tags)
        act("INCAR: " + ", ".join(f"{k} = {v}" for k, v in tags.items()))
        continue

    oc = outcar(d)
    if oc is None:
        print("  no OUTCAR: not run yet / failed -> give it with --rerun"); continue
    o = read_outcar(oc); i = read_incar(inc) if os.path.isfile(inc) else {}
    print("  run used: " + ", ".join(f"{k}={v}" for k, v in o.items() if v is not None))
    # report other differences between the present INCAR and the run
    for k in ("ENCUT", "AEXX", "HFSCREEN", "NSW"):
        if o[k] is not None and k in i and num(i[k]) is not None and abs(num(i[k]) - o[k]) > 1e-6:
            print(f"  !! {k}: INCAR {i[k]} but the run used {o[k]}  (check by hand)")
    if None in (o["ISMEAR"], o["SIGMA"], o["ISPIN"]):
        print("  !! ISMEAR/SIGMA/ISPIN not found in the OUTCAR -> INCAR left unchanged, check by hand"); continue
    tags = {"ISMEAR": str(o["ISMEAR"]), "SIGMA": f"{o['SIGMA']:g}", "ISPIN": str(o["ISPIN"])}
    mag = o["MAG"][0] if o["MAG"] else None
    if o["NUPDOWN"] is not None and o["NUPDOWN"] >= 0:
        tags["NUPDOWN"] = f"{o['NUPDOWN']:g}"
    elif o["NUPDOWN"] is None and odd and mag is not None and abs(mag - 1) < 1e-3:
        tags["NUPDOWN"] = "1"; print("  NUPDOWN not found in the OUTCAR, but final moment = 1.000 -> NUPDOWN = 1")
    if odd and (mag is None or abs(mag - 1) > 1e-2):
        print(f"  !! odd electron count but final moment = {mag}: this run is NOT the NUPDOWN 1 state")
    changed = [k for k, v in tags.items() if num(i.get(k)) != num(v)] + \
              [k for k in ("NUPDOWN",) if k in i and k not in tags]
    if changed:
        if not DRY and not os.path.exists(inc + TAG): shutil.copy(inc, inc + TAG)
        write_incar(inc, tags, remove=("NUPDOWN",) if "NUPDOWN" not in tags else ())
        act(f"INCAR fixed ({', '.join(changed)}) -> " + ", ".join(f"{k} = {v}" for k, v in tags.items())
            + f"; old INCAR kept as INCAR{TAG}")
    else:
        print("  INCAR already matches the run")
    pos, orig = os.path.join(d, "POSCAR"), os.path.join(d, "POSCAR-orig")
    if os.path.isfile(orig) and os.path.isfile(pos) and not filecmp.cmp(pos, orig, shallow=False):
        if not DRY:
            if not os.path.exists(pos + TAG): shutil.copy(pos, pos + TAG)
            shutil.copy(orig, pos)
        act(f"POSCAR restored from POSCAR-orig; rewritten one kept as POSCAR{TAG}")
print("done" + (" (dry run, nothing changed)" if DRY else ""))
