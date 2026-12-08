#!/bin/bash
# setup_dscf_excited.sh — ΔSCF with an explicit "hole + electron" configuration beyond the crossing:
#   occupy bands 1..(NOCC-1) and the localized band B_loc (> NOCC); band NOCC (CB-like) is left EMPTY.
# Needed because "occupy bands 1..NOCC" is identical to aufbau when the localized orbital has moved above
# the CB edge (it then has an index > NOCC), so the earlier ΔSCF reproduced the adiabatic points.
#
# Run inside a NEW directory, e.g. .../ccd333/Si_Ga1_0_-1_dscf2/q_-1
#   SRC=../../Si_Ga1_0_-1_sigma0.001/q_-1 NOCC=433 bash setup_dscf_excited.sh 0.8:435 0.9:436 1.0:436 1.1:437 1.2:437
# Each argument is ratio:B_loc (B_loc from find_loc_band.py on the ADIABATIC point of the same ratio).
# Every point starts from the adiabatic WAVECAR of the SAME geometry (the localized orbital exists there as an
# empty band); if that WAVECAR is missing the script stops.
set -euo pipefail
SRC=${SRC:?set SRC}; NOCC=${NOCC:?set NOCC}; RUN=${RUN:-run_vasp_CA001.sh}; FORCE=${FORCE:-0}
[ $# -ge 1 ] || { echo "give ratio:B_loc pairs"; exit 1; }

for pair in "$@"; do
  r=${pair%%:*}; B=${pair##*:}; s=$SRC/disp_$r; d=disp_$r
  [ -d "$s" ] || { echo "missing $s"; exit 1; }
  [ -s "$s/WAVECAR" ] || { echo "$s/WAVECAR missing -> rerun that adiabatic point or chain from a neighbour"; exit 1; }
  if ls $d/OUTCAR* >/dev/null 2>&1 && [ "$FORCE" != 1 ]; then echo "$d has output (FORCE=1)"; exit 1; fi
  [ "$B" -gt "$NOCC" ] || { echo "B_loc=$B must be > NOCC=$NOCC (otherwise this is aufbau)"; exit 1; }
  o=$s/OUTCAR-finish; [ -f $o ] || o=$s/OUTCAR
  NB=$(grep -m1 -o "NBANDS= *[0-9]*" $o | grep -o "[0-9]*$")
  NK=$(grep -m1 -o "NKPTS = *[0-9]*" $o | grep -o "[0-9]*$")
  ISP=$(grep -m1 -o "ISPIN  = *[0-9]*" $o | grep -o "[0-9]*$")
  mkdir -p $d
  if [ -f $s/POSCAR-orig ]; then cp $s/POSCAR-orig $d/POSCAR; else cp $s/POSCAR $d/POSCAR; fi
  cp $s/KPOINTS $s/POTCAR $s/$RUN $s/WAVECAR $s/single_point_spec.json $d/
  [ -f $s/prior_info.yaml ] && cp $s/prior_info.yaml $d/
  blk="$((NOCC-1))*1.0 $((B-NOCC))*0.0 1.0 $((NB-B))*0.0"
  F=""; for k in $(seq 1 $NK); do F="$F $blk"; done
  sed -e '/^ *ISMEAR/d' -e '/^ *SIGMA/d' -e '/^ *ALGO/d' -e '/^ *ISTART/d' -e '/^ *LDIAG/d' -e '/^ *NBANDS/d' \
      -e '/^ *FERWE/d' -e '/^ *FERDO/d' -e '/^ *NELM *=/d' -e '/^ *NUPDOWN/d' $s/INCAR > $d/INCAR
  sed -i -e '$a\' $d/INCAR
  {
    echo ""
    echo "# ΔSCF excited configuration: band $NOCC empty, localized band $B occupied ($NK k-points)"
    echo "ISMEAR = -2"; echo "NBANDS = $NB"; echo "FERWE  =$F"
    [ "$ISP" = 2 ] && echo "FERDO  =$F"
    echo "LDIAG  = .FALSE."; echo "ALGO   = All"; echo "NELM   = 200"; echo "ISTART = 1"
  } >> $d/INCAR
  echo "$d: B_loc=$B NBANDS=$NB NKPTS=$NK ISPIN=$ISP"; grep FERWE $d/INCAR
done
echo; echo "Independent jobs (each starts from its own adiabatic WAVECAR):"
echo "  for p in $*; do (cd disp_\${p%%:*} && qsub $RUN); done"
