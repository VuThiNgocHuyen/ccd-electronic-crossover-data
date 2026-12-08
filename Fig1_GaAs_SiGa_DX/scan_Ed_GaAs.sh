#!/bin/bash
# scan_Ed_GaAs.sh — rebuild the q_-1 potential curve with a chosen disp_0.9 point and scan the donor binding energy
# Run inside .../ccd333/Si_Ga1_0_-1_diabatic :
#   bash scan_Ed_GaAs.sh b435     # disp_0.9 = ΔSCF, band 435 occupied   (Si_Ga1_0_-1_dscf_ispin1)
#   bash scan_Ed_GaAs.sh alt09    # disp_0.9 = ΔSCF, band 434 occupied   (Si_Ga1_0_-1_dscf_ispin1_alt)
# Smoothing spline (patched fitting_func.py):
#   CCD_SPLINE_SMOOTH=0.05 CCD_SPLINE_NOISY_Q=5.0:7.8 TAG=_smooth bash scan_Ed_GaAs.sh b435
# Results are kept in scan_<label><TAG>/ (one log + ccd.json/pdf per E_d) and summarized in scan_<label>/summary.txt
set -euo pipefail
LABEL=${1:?give b435 or alt09}
case $LABEL in
  b435)  SRC09=../../Si_Ga1_0_-1_dscf_ispin1/q_-1/disp_0.9 ;;
  alt09) SRC09=../../Si_Ga1_0_-1_dscf_ispin1_alt/q_-1/disp_0.9 ;;
  *) echo "unknown label $LABEL"; exit 1 ;;
esac
EDS=${EDS:-"0 0.05 0.10 0.15 0.20 0.23"}
PBES=../../../defects333/perfect/perfect_band_edge_state.json
UC=../../../unitcell/unitcell.yaml
NDCR=../../../defects333/Si_Ga1-DX_-1/calc_results.json
NDDE=../../../defects333/Si_Ga1-DX_-1/defect_entry.json

# ---- 1. q_-1: point disp_0.9 to the chosen ΔSCF run and rebuild the potential curve ----
cd q_-1
rm -f disp_0.9 && ln -s $SRC09 disp_0.9
echo "disp_0.9 -> $(readlink disp_0.9)"
pydefect_vasp cr -d disp_0.9                                        > /dev/null
pydefect_vasp beoi -d disp_0.9 -pbes $PBES --no_participation_ratio > /dev/null
pydefect bes -d disp_0.9 -pbes $PBES                                > /dev/null
pydefect_ccd make-ccd-corrections -d disp_0.9 -u $UC -ndcr $NDCR -ndde $NDDE -p potential_curve_spec.json > /dev/null 2>&1
pydefect_ccd make-single-points -d disp_*                           > /dev/null
pydefect_ccd make-potential-curve -d disp_* --fitting-func spline   | grep -v "INFO" || true
cd ..

# ---- 2. scan E_d and keep every result ----
OUT=scan_${LABEL}${TAG:-}; mkdir -p $OUT
cp q_-1/potential_curve.json $OUT/potential_curve_qm1.json
: > $OUT/summary.txt
for ed in $EDS; do
  pydefect_ccd make-ccd --ccd_init ccd_init.json --ground-pot-curve q_0/potential_curve.json \
      --excited-pot-curve q_-1/potential_curve.json --energy-alignment formation-energy \
      --donor-binding-energy $ed > $OUT/Ed_$ed.log 2>&1
  mkdir -p $OUT/Ed_$ed
  cp ccd.json ccd.pdf ccd_three_curves.pdf $OUT/Ed_$ed/ 2>/dev/null || true
  { echo "== $LABEL  E_d = $ed"
    grep -A12 "red-blue crossings" $OUT/Ed_$ed.log | grep -E "Q=" || echo "   (no red-blue crossing printed; see $OUT/Ed_$ed.log)"
  } | tee -a $OUT/summary.txt
done
echo; echo "summary: $OUT/summary.txt"
