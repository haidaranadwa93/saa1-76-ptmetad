# From the original scripts to this repository

## File map

| Original | New |
|----------|-----|
| replicas_preparation.sh | hpc/03_prepare_replicas.sh |
| md.sh | hpc/04_run_ptmetad.slurm + hpc/05_submit_chain.sh |
| (extending by hand → topol_2..4.tpr) | hpc/06_extend.sh |
| (gmx energy, demux.pl, plumed driver by hand) | hpc/07_collect_for_analysis.sh |
| descriptors_native_state.txt, descriptors_unfolded_state.txt | inputs/plumed/descriptors.dat + hpc/02_descriptors.sh |
| plumed_temp.dat | inputs/plumed/ptmetad.dat.in |
| plumed-ref.dat, plumed-1 … plumed-13.dat | inputs/plumed/minimum_cvs.dat.in |
| (plumed file that made COLVARs.dat) | inputs/plumed/trajectory_cvs.dat |
| config.yaml | config/analysis.yaml (+ config/hpc.env) |
| 2_class_HLDA.py | scripts/01_hlda.py |
| pe.py, pe_all.py, diffusion.py, num_round_trips_in_temp_space.py, comb_CV_plot.py | scripts/02_exchange_diagnostics.py |
| modi_COLVAR.6 (by hand) | scripts/03_match_colvar.py |
| 1d_FES-final.py, 2d_FES.py | scripts/04_fes.py |
| select-conformers.py | scripts/05_select_minima.py |
| calculate_averages.py, final_COLVARs.dat (by hand), plotting-02.py | scripts/06_minima_cvs.py |
| av_std.py | scripts/cv_stats.py (and std_min.dat from step 6) |
| gmx sasa / gmx analyze loops, sasa.py, sasa-total.py, bars_all_res.py, bars_with_ref.py, lines_with_ref.py, av_with_ref.py | scripts/07_sasa.py |
| SASA_readme.txt (mdmat commands) | scripts/08_contact_maps.py |
| ss_analysis.py | scripts/09_secondary_structure.py |
| resample-2.py | scripts/10_resample.py |
| README_ SAA1-76 Thermodynamic Study.docx, WORKFLOW_OVERVIEW.md | README.md |

## Same results

Weights `exp(V/kBT)` (normalised), 30 bins, equilibration cut, frames
`[eq:-1]`, empty-bin floor 1e-10 (1D), FES shift (2D), left-edge bin
positions, HLDA algorithm, minimum windows (inclusive), plain averages,
first-frame total SASA, DSSP populations, round-trip counting.
`tests/test_equivalence.py` checks each against a copy of the original code.

## Technical fixes (no change to the published numbers)

| Where | Before | Now |
|-------|--------|-----|
| md.sh | no `-cpi`: a resubmitted job restarted from t = 0; `-maxh 24` = wall time | `-cpi state.cpt`, `-maxh 23.5`, chained jobs |
| replicas_preparation.sh | `sed s/temp/…/` replaced every "temp"; no error checks; absolute paths | `@TEMP@` outside comments only; `set -euo pipefail`; grompp checked; paths from hpc.env |
| replicas_preparation.sh | npt.gro copied by hand into every replica | `START_MODE=single` copies `START_GRO` (same result); `frames` is available for future runs |
| md.sh, replicas_preparation.sh | project account and paths in the scripts | in hpc.env (not committed) |
| select-conformers.py | `echo -e` through `/bin/sh` (prints "-e" on Debian/Ubuntu) | group choices passed directly to trjconv |
| select-conformers.py + plumed-N.dat | both wrote COLVARs-N.dat; `RESTART` appended to it | colvar_selected.dat and COLVAR_cvs.dat, no RESTART |
| select-conformers.py | frame = time column + 1 | frame = row + 1 (identical when time = frame index) |
| 1d/2d_FES | `exp(V/kBT)` could overflow | largest exponent subtracted first (cancels in the normalisation) |
| 1d/2d_FES | no check that bias and CV files have the same frames | lengths checked; step 3 builds the bias file from the trajectory times |
| pe.py | replicas 10, 20 … plotted twice, 73–78 never | groups of 10 covering all replicas |
| 2_class_HLDA.py | files opened 10× and never closed | read once |
| resample-2.py | no random seed | `resample.seed` |
| ss_analysis.py | y label "%SS" on fractions | "Fraction of residues" |
| bars_*.py, lines_with_ref.py | residues 60-66 highlighted in red, extra 60-66 plots | removed |
| gmx analyze -av > average_minimum*.xvg | average total SASA from gmx analyze output | mean (and std) computed directly from area_minimum*.xvg |
| minimum_<i>.xtc / .pdb | renamed by hand | fit_selected_frames.xtc / selected_frames.pdb in results/minima/<pathway>/minimum_XX/ |
| SASA_readme.txt | loop over minima 1–11 | all minima in the config |
| all | values hard-coded in many scripts | config/analysis.yaml |

## Options that change the result (off by default)

| Option | Default (published) | Alternative |
|--------|---------------------|-------------|
| `fes.include_last_frame` | false (`[eq:-1]`) | true |
| `fes.bin_position` | left_edge | center |
| `fes.empty_bin_value` | 1e-10 | null (empty bins left blank) |
| `sasa.total_from` | first_frame | mean |
| `01_hlda.py --chunk-covariance` | off | covariance also per chunk |
