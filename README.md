# ccd-electronic-crossover-data
Input files and data for **Electronic crossovers of the trapped carrier at the configuration coordinate crossing: nonradiative capture in sp-bonded semiconductors**

Each figure combines
- panels (a, b): Kohn–Sham (KS) levels above the three-curve configuration coordinate diagram (CCD), drawn with Python from the CCD data in `data/` (copied from the cluster as `paper_fig_data_final/`);
- orbital panels, drawn with VESTA. The orbital densities are given as light-weight volumetric files (`*_lw`, made with vise `lwvd`, border fraction 0.1): each grid value is 1 where the density exceeds 10 % of its maximum and 0 elsewhere, which reproduces the isosurfaces of the paper (10 % of the maximum). Open the `*_lw.vesta` files. The spin density of Fig. 2(c) has both signs and is given in full (`MAG_disp_1.0.vasp.gz`, `gunzip` first).


## Common
- `common/plot_ks_ccd_spin.py` (and the earlier `common/plot_ks_ccd.py`): KS panels above the three-curve CCD on the same Q axis.

## Fig. 1  Si_Ga DX center in GaAs  (`Fig1_GaAs_SiGa_DX/`, data `data/Fig1_GaAs_SiGa_DX/`)
- (a, b) `plot_ks_ccd_spin.py --qm1-curve scan_b435_smooth/potential_curve_qm1.json --disp09 dscf_ispin1_q-1/disp_0.9 ...`
  DX⁻ curve: spin-polarized points (disp ≤ 0.4), spin-restricted points (0.5, 0.6), ΔSCF points (0.7–1.2; band 435 at disp 0.9), weighted smoothing spline.
- (c) `PARCHG.0433_ups0.001_q-1d_0.0.ALLK_lw` — DX orbital at the DX⁻ minimum.
- (d) `PARCHG.0433_upispin1_q-1d_0.8.ALLK_lw` — conduction-band-like orbital at Q = 1.62 amu^1/2 Å.
- (e) `PARCHG.0434_ispin1_q-1_d_0.8.ALLK_lw` — DX orbital at Q = 1.62 amu^1/2 Å.
- ΔSCF set-up and checks: `setup_dscf_excited.sh`, `check_dscf.py`, `find_loc_band.py`; E_d scan: `scan_Ed_GaAs.sh`.

## Fig. 2  V_P in NaP  (`Fig2_NaP_VP/`, data `data/Fig2_NaP_VP/` = stage_s001)
- (a, b) `plot_nap_extrap.py --ground-curve q_0/potential_curve.json --excited-curve q_1/potential_curve.json --ccd-init ccd_init.json --excited-min 0.359 --vp-max 0.7 ...`
  (V⁺ curve extrapolated along a straight line with the average slope of the last three points before the crossover).
- (c) `MAG_disp_1.0.vasp` (+ `MAG_disp_1.0.vesta`, `render_spin_density.py`) — spin density of V_P⁺ at the V_P⁰ structure.
- (d) `plot_nap_spin_vs_bond.py` — sum of local moments versus the P_a–P_b distance (reads `OUTCAR-finish` of q_1).

## Fig. 3  Trivacancy V3 in Si  (`Fig3_Si_V3/`, data `data/Fig3_Si_V3/`)
- (a, b) `make_stage_ccds_V3Si.sh` (stage `stage_loc_harm`: harmonic fit of the V⁻ points with disp ≤ 1.0; KS panels from all points), alignment with the host CBM.
- (c, d) `V3_groups_parchg_disp0.0_lw.vasp`, `V3_groups_parchg_disp1.5_lw.vasp` (+ `.vesta`, `render_v3_orbital.py`, `v3_topview.py`) — orbital on group A at the V⁻ minimum and on group B past the V⁰ structure.
- Group weights: `plot_v3_group_weights.py` (A = Si 66, 13, 192; B = Si 24, 96, 147; C = Si 93, 75, 170).

## Fig. 4  Be_Ga in GaN  (`Fig4_GaN_BeGa/`, data `data/Fig4_GaN_BeGa/`)
- (a, b) `make_stage_ccds_BeGa.sh` (stage `stage_loc0.6_harm`: harmonic fit of the Be⁰ points with disp ≤ 0.6, i.e. Q ≤ −1.11 amu^1/2 Å), then
  `plot_BeGa_demchenko_spin.py --eps 0.565 --shallow-dE 0.221 --shallow-dq 0.047 ...`
- (c) `PARCHG.1345_down_q0_d0.0.ALLK_lw` — hole orbital at the polaron minimum.
- (d) `PARCHG.1345_down_defectshallow.ALLK_lw` — hole orbital in the relaxed shallow state.

## Data (`data/`)
For every CCD point: `INCAR`, `KPOINTS`, `POSCAR`, `EIGENVAL` (NaP q_1 also `OUTCAR-finish`), and the pydefect_ccd JSON files (`ccd_init.json`, `potential_curve*.json`). POTCAR files are not included (VASP licence).

