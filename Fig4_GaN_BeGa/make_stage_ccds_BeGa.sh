#!/bin/bash
# make_stage_ccds_BeGa.sh — three-curve CCD of Be_Ga in GaN (0/−) with different treatments of the q_0 (Be⁰ polaron) branch,
# without touching the existing data (each stage = new directory of symlinks + its own potential curves / ccd).
# Run inside .../GaN_Be_Ga/ccd/Be_Ga1_-1_0 :   bash make_stage_ccds_BeGa.sh
#
# Diagnostics (30 Oct 2026): q_0 hole orbital = band 1345 (spin down, empty).
#   disp 0.0–0.8 : PR 0.009 → 0.23, E(q0,r) − E(q-1,1−r) varies       → localized (deep polaron)
#   disp 0.9–1.2 : PR 0.49–0.56, level pinned at VBM + 0.15 eV, ΔE const (±6 meV) → shallow (band-edge) branch
# Stages:
#   stage_all        : all q_0 points (adiabatic, deep + shallow), spline            [what DFT gives directly]
#   stage_loc<X>_harm : q_0 only disp ≤ X (X in LOCMAXS, default 0.5 0.6 0.8), harmonic fit + extrapolation
#   (quartic dropped 30 Oct: extrapolation beyond disp 0.8 bends down, E_rel 0.044 eV < shallow branch → unphysical)
#   Be⁰ adiabatic energies: max 0.283 eV at disp 0.7, shallow local min 0.237 eV at disp 1.0 → disp 0.7–0.8 already
#   lowered by deep/shallow mixing; LOCMAX 0.5/0.6 vs 0.8 shows the sensitivity.
#   q_-1 (Be⁻, closed shell, no spin breaking) : all points, spline, in every stage
# Output: ccd3_stage_*.pdf, ccd_stage_*.log, ks_ccd_BeGa_stage_*.pdf (if plot_ks_ccd.py found), montage ccd3_BeGa_stages.pdf
set -uo pipefail
BASE=$PWD
ROOT=$(cd $BASE/../.. && pwd)                       # .../GaN_Be_Ga
LOCMAXS=${LOCMAXS:-"0.5 0.6 0.8"}
EXCMIN=${EXCMIN:-0.313}                             # ε(0/−) − E_VBM: Be⁻ + h⁺(VBM) above the Be⁰ minimum
PBES=${PBES:-$(ls $ROOT/defects/perfect/perfect_band_edge_state.json 2>/dev/null || find $ROOT -name perfect_band_edge_state.json 2>/dev/null | head -1)}
UC=${UC:-$(ls $ROOT/unitcell/unitcell.yaml 2>/dev/null || find $ROOT -name unitcell.yaml 2>/dev/null | head -1)}
D0=$ROOT/defects/Be_Ga1_0; DM=$ROOT/defects/Be_Ga1_-1
PKS=${PKS:-$(ls $BASE/plot_ks_ccd.py /work/huyenvu/Project_carrier_capture/NaP/ccd_0_+1/plot_ks_ccd.py 2>/dev/null | head -1)}
MON=${MON:-$(ls $BASE/montage_pdfs.py /work/huyenvu/Project_carrier_capture/NaP/ccd_0_+1/montage_pdfs.py 2>/dev/null | head -1)}
echo "PBES = $PBES"; echo "UC   = $UC"; echo "defects: $D0 , $DM"; echo "plot_ks_ccd = ${PKS:-none}"; echo "montage = ${MON:-none}"
for f in "$PBES" "$UC" $D0/calc_results.json $D0/defect_entry.json $DM/calc_results.json $DM/defect_entry.json; do
  [ -s "$f" ] || { echo "!! missing: $f   (set PBES=... UC=... on the command line)"; exit 1; }; done

prep () {   # $1 = q dir, $2 = defect dir for corrections, $3 = fitting function
  ( cd $1
    pydefect_vasp cr -d disp_*                                        > /dev/null 2>&1
    pydefect_vasp beoi -d disp_* -pbes $PBES --no_participation_ratio > /dev/null 2>&1
    pydefect bes -d disp_* -pbes $PBES                                > /dev/null 2>&1
    pydefect_ccd make-ccd-corrections -d disp_* -u $UC -ndcr $2/calc_results.json \
        -ndde $2/defect_entry.json -p potential_curve_spec.json > /dev/null 2>&1
    pydefect_ccd make-single-points -d disp_*                         > /dev/null 2>&1
    pydefect_ccd make-potential-curve -d disp_* --fitting-func $3     > /dev/null 2>&1
    [ -s potential_curve.json ] && echo "  ok  $1 ($3, $(ls -d disp_* | wc -l) points)" \
      || echo "  !! no potential_curve.json in $1 (run the pydefect commands there by hand to see the error)" )
}
mkccd () {  # $1 = stage dir
  ( cd $1
    pydefect_ccd make-ccd --ccd_init ccd_init.json --ground-pot-curve q_0/potential_curve.json \
        --excited-pot-curve q_-1/potential_curve.json --energy-alignment formation-energy > $BASE/ccd_$(basename $1).log 2>&1
    cp ccd_three_curves.pdf $BASE/ccd3_$(basename $1).pdf 2>/dev/null && echo "  written ccd3_$(basename $1).pdf" \
      || echo "  !! make-ccd failed for $1, see ccd_$(basename $1).log" )
}
kspl () {   # $1 = stage dir : KS panels (all original points) above the CCD
  [ -n "$PKS" ] || return
  ( cd $1 && python $PKS --ground-curve q_0/potential_curve.json --excited-curve q_-1/potential_curve.json \
      --excited-min $EXCMIN --labels "Be\$_{Ga}^0\$" "Be\$_{Ga}^-\$ + h\$^+\$" "Be\$_{Ga}^0\$ + e\$^-\$ + h\$^+\$" \
      --ks "Be\$_{Ga}^0\$ (q = 0), spin down (hole)|$BASE/q_0/disp_*|down|0|1345" \
      --ks "Be\$_{Ga}^-\$ (q = −1), spin up|$BASE/q_-1/disp_*|up|1|1345" \
      --bands 1341 1347 --out $BASE/ks_ccd_BeGa_$(basename $1).pdf > $BASE/ks_ccd_$(basename $1).log 2>&1 \
      && echo "  written ks_ccd_BeGa_$(basename $1).pdf" || echo "  !! plot_ks_ccd failed, see ks_ccd_$(basename $1).log" )
}
newstage () {  # $1 = stage name, $2 = max disp for q_0
  rm -rf $BASE/$1; mkdir -p $BASE/$1/q_0 $BASE/$1/q_-1
  cp $BASE/ccd_init.json $BASE/$1/
  cp $BASE/q_0/potential_curve_spec.json $BASE/$1/q_0/; cp $BASE/q_-1/potential_curve_spec.json $BASE/$1/q_-1/
  for d in $BASE/q_0/disp_*; do r=${d##*disp_}
    python3 -c "import sys; sys.exit(0 if float('$r') <= float('$2') + 1e-6 else 1)" && ln -s $d $BASE/$1/q_0/disp_$r; done
  for d in $BASE/q_-1/disp_*; do ln -s $d $BASE/$1/q_-1/$(basename $d); done
}

echo "== q_-1 (shared by all stages)"
newstage stage_all 99
prep $BASE/stage_all/q_-1 $DM spline
echo "== stage_all";       prep $BASE/stage_all/q_0 $D0 spline
mkccd $BASE/stage_all; kspl $BASE/stage_all
STAGES="all"
for X in $LOCMAXS; do
  name=stage_loc${X}_harm; STAGES="$STAGES loc${X}_harm"
  echo "== $name (q_0 disp ≤ $X, harmonic)"
  newstage $name $X
  cp $BASE/stage_all/q_-1/potential_curve.json $BASE/$name/q_-1/
  prep $BASE/$name/q_0 $D0 harmonic
  mkccd $BASE/$name; kspl $BASE/$name
done

if [ -n "$MON" ]; then
  L=""; for s in $STAGES; do mkdir -p $BASE/_m/$s; cp $BASE/ccd3_stage_$s.pdf $BASE/_m/$s/ccd_three_curves.pdf 2>/dev/null; L="$L $BASE/_m/$s/ccd_three_curves.pdf"; done
  python $MON --ncol 4 --title "Be_Ga GaN (0/−): q_0 all points (spline) | q_0 localized only, harmonic (disp ≤ $LOCMAXS)" --out $BASE/ccd3_BeGa_stages.pdf $L
  rm -rf $BASE/_m
  L=""; for s in $STAGES; do mkdir -p $BASE/_m/$s; cp $BASE/ks_ccd_BeGa_stage_$s.pdf $BASE/_m/$s/ks.pdf 2>/dev/null && L="$L $BASE/_m/$s/ks.pdf"; done
  [ -n "$L" ] && python $MON --ncol 4 --title "Be_Ga GaN (0/−): KS + CCD" --out $BASE/ks_ccd_BeGa_stages.pdf $L
  rm -rf $BASE/_m
fi
echo; echo "== E_rel and crossings from plot_ks_ccd (excited_min = $EXCMIN eV; blue–black = hole capture Be⁻ + h⁺ → Be⁰)"
for s in $STAGES; do echo "-- $s"; grep -E "no fitting_func|E_rel of ground" $BASE/ks_ccd_stage_$s.log 2>/dev/null; grep -A1 "excited_min  |" $BASE/ks_ccd_stage_$s.log 2>/dev/null | tail -1; done
echo; echo "== make-ccd offsets"; for s in $STAGES; do echo "-- $s"; grep -iE "^offset" $BASE/ccd_stage_$s.log | head -1; done
