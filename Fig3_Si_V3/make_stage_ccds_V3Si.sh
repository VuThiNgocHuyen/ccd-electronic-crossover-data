#!/bin/bash
# make_stage_ccds_V3Si.sh — KS eigenvalues above the three-curve CCD for the Si vacancy (−/0), without touching the data
# Run inside .../Si_Vacancy/ccd/Va_Si_-1_0 :   bash make_stage_ccds_V3Si.sh
# ground  = q_-1 (V⁻, Q = 0 at its minimum), excited = q_0 (V⁰ + e⁻ at the CBM), Q_diff = 1.987
# Stages (new symlink dirs; original disp_* untouched apart from regenerated pydefect json files):
#   stage_all     : all points of both charges, spline
#   stage_loc_harm: q_-1 only disp ≤ LOCMAX (default 1.0 = localized V⁻ branch, between V⁻ and V⁰ geometries), harmonic
# EXCMIN = (V⁰ + e⁻ at host CBM) − V⁻ minimum. Default 0.255 eV = (CBM − VBM) − [E(q−1) − E(q0)] with the
#   UNCORRECTED energies of ccd_init (8.364 − 7.469 = 0.895 eV → ε(−/0) = VBM + 0.895). With the eFNV-corrected
#   energies (8.621) it would be −0.002 eV (correction 0.257 suspected double-counted; unresolved) → change EXCMIN to test.
set -uo pipefail
BASE=$PWD
ROOT=$(cd $BASE/../.. && pwd)                       # .../Si_Vacancy
LOCMAX=${LOCMAX:-1.0}
EXCMIN=${EXCMIN:-0.255}
PBES=${PBES:-$(ls $ROOT/defects/perfect/perfect_band_edge_state.json 2>/dev/null || find $ROOT -name perfect_band_edge_state.json 2>/dev/null | head -1)}
UC=${UC:-$(ls $ROOT/unitcell/unitcell.yaml 2>/dev/null || find $ROOT -name unitcell.yaml 2>/dev/null | head -1)}
DM=$ROOT/defects/Va_Si1_-1; D0=$ROOT/defects/Va_Si1_0
PKS=${PKS:-$(ls $BASE/plot_ks_ccd.py 2>/dev/null | head -1)}
MON=${MON:-$(ls $BASE/montage_pdfs.py 2>/dev/null | head -1)}
echo "PBES = $PBES"; echo "UC   = $UC"; echo "plot_ks_ccd = ${PKS:-none}"; echo "EXCMIN = $EXCMIN eV, LOCMAX = $LOCMAX"
for f in "$PBES" "$UC" $D0/calc_results.json $D0/defect_entry.json $DM/calc_results.json $DM/defect_entry.json "$PKS"; do
  [ -s "$f" ] || { echo "!! missing: $f"; exit 1; }; done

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
kspl () {   # $1 = stage dir
  ( cd $1 && python $PKS --ground-curve q_-1/potential_curve.json --excited-curve q_0/potential_curve.json \
      --excited-min $EXCMIN --labels "V\$_{Si}^-\$" "V\$_{Si}^0\$ + e\$^-\$" "V\$_{Si}^-\$ + e\$^-\$ + h\$^+\$" \
      --ks "V\$_{Si}^-\$ (q = −1), spin up|$BASE/q_-1/disp_*|up|0|427" \
      --ks "V\$_{Si}^0\$ (q = 0), spin up|$BASE/q_0/disp_*|up|1|427" \
      --bands 422 432 --out $BASE/ks_ccd_V3Si_$(basename $1).pdf > $BASE/ks_ccd_$(basename $1).log 2>&1 \
      && echo "  written ks_ccd_V3Si_$(basename $1).pdf" || echo "  !! plot_ks_ccd failed, see ks_ccd_$(basename $1).log" )
}
newstage () {  # $1 = stage name, $2 = max disp for q_-1
  rm -rf $BASE/$1; mkdir -p $BASE/$1/q_0 $BASE/$1/q_-1
  cp $BASE/ccd_init.json $BASE/$1/
  cp $BASE/q_0/potential_curve_spec.json $BASE/$1/q_0/; cp $BASE/q_-1/potential_curve_spec.json $BASE/$1/q_-1/
  for d in $BASE/q_-1/disp_*; do r=${d##*disp_}
    python3 -c "import sys; sys.exit(0 if float('$r') <= float('$2') + 1e-6 else 1)" && ln -s $d $BASE/$1/q_-1/disp_$r; done
  for d in $BASE/q_0/disp_*; do ln -s $d $BASE/$1/q_0/$(basename $d); done
}

echo "== stage_all"
newstage stage_all 99
prep $BASE/stage_all/q_0 $D0 spline
prep $BASE/stage_all/q_-1 $DM spline
kspl $BASE/stage_all
echo "== stage_loc_harm (q_-1 disp ≤ $LOCMAX, harmonic)"
newstage stage_loc_harm $LOCMAX
cp $BASE/stage_all/q_0/potential_curve.json $BASE/stage_loc_harm/q_0/
prep $BASE/stage_loc_harm/q_-1 $DM harmonic
kspl $BASE/stage_loc_harm
if [ -n "$MON" ]; then
  mkdir -p $BASE/_V3Si/all $BASE/_V3Si/loc_harm
  cp $BASE/ks_ccd_V3Si_stage_all.pdf $BASE/_V3Si/all/ks.pdf; cp $BASE/ks_ccd_V3Si_stage_loc_harm.pdf $BASE/_V3Si/loc_harm/ks.pdf
  python $MON --ncol 2 --title "V_Si (−/0): all points (spline) | V⁻ localized only, disp ≤ $LOCMAX (harmonic)" \
     --out $BASE/ks_ccd_V3Si_stages.pdf $BASE/_V3Si/all/ks.pdf $BASE/_V3Si/loc_harm/ks.pdf; rm -rf $BASE/_V3Si
fi
echo; for s in all loc_harm; do echo "-- $s"; grep -E "no fitting_func|E_rel of ground" $BASE/ks_ccd_stage_$s.log; grep -A1 "excited_min  |" $BASE/ks_ccd_stage_$s.log | tail -1; done
