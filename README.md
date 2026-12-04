# SAA1-76 misfolding with HLDA + Parallel-Tempering Metadynamics

Simulation inputs, HPC job scripts and analysis code for

> H. Nadwa, Z. F. Brotzakis, A. Santucci, D. Braconi, M. Vendruscolo.
> *Destabilization of Helix III Initiates Early Serum Amyloid A Misfolding by
> Exposing Its Amyloidogenic Core.* J. Phys. Chem. Lett. **2025**, 16, 13190–13198.
> [doi:10.1021/acs.jpclett.5c03467](https://doi.org/10.1021/acs.jpclett.5c03467)

A one-dimensional collective variable is built with Harmonic Linear
Discriminant Analysis (HLDA) from the helicity of the three helices and the
contacts between them, and biased with Parallel-Tempering Metadynamics
(PT-MetaD, 79 replicas, 300–450 K, 50 ns each). Free-energy surfaces at 310 K
are obtained by reweighting; the minima along the minimum-energy pathways are
characterised by helicity, helix–helix distances, Rg, SASA and secondary
structure.

Simulation data (COLVAR/HILLS files, trajectories): `<Zenodo DOI>`

---

## Contents

```
config/            analysis.yaml (all analysis parameters), hpc.env (HPC settings)
inputs/plumed/     PLUMED inputs: descriptors, PT-MetaD bias, CVs for analysis
inputs/            README.md: the input files you add (structures, topology, mdp)
hpc/               SLURM/bash scripts for CINECA Leonardo (steps H0-H7)
scripts/           analysis steps 01-10 (Python)
src/saa_ptmetad/   code shared by the analysis steps
run_analysis.sh    runs analysis steps 01-10 in order
tests/             checks that the code reproduces the original calculations
docs/              directory layout (Leonardo + laptop), migration from the old
                   scripts, git workflow
```

## Software

| Software | Version | Used for |
|----------|---------|----------|
| GROMACS (PLUMED-patched, MPI, CUDA) | 2022.3 (Leonardo module `gromacs/2022.3--openmpi--4.1.6--gcc--12.2.0-cuda-12.1`) | all MD |
| PLUMED | `<plumed info --version>` | bias, CVs, `plumed driver` |
| Force field | CHARMM36m (`charmm36-jul2020.ff`), TIP3P water | |
| Python ≥ 3.9 | see `environment.yml` | analysis |
| MEPSA | `<version>` | minimum-energy paths on the 2D FES (external, manual) |
| demux.pl | from the GROMACS source (`scripts/demux.pl`) | replica trajectories |

```bash
conda env create -f environment.yml      # or: python -m venv ... && pip install -e .[md,test]
conda activate saa-ptmetad
pip install -e .                          # makes src/saa_ptmetad importable
pytest                                    # ~10 s: the code reproduces the original formulas
```

## Simulation protocol (Computational Methods of the paper)

| | |
|---|---|
| Starting structure | PDB 4IP9, residues 77–104 removed (SAA1-76); uncapped (charged) termini |
| System | CHARMM36m, TIP3P, cubic box (1.0 nm from the protein), Na⁺/Cl⁻ to neutralise + 0.15 M |
| Minimisation | steepest descent, F_max < 1000 kJ mol⁻¹ nm⁻¹ |
| Equilibration | 100 ps NVT then 100 ps NPT, 310 K, 1 atm, position restraints, V-rescale, Parrinello–Rahman |
| Interactions | PME, 1.0 nm real-space cut-off; 1.0 nm LJ cut-off; LINCS (all bonds); 2 fs |
| HLDA boundary states | 20 ns at 310 K (folded) and 500 K (unfolded) |
| HLDA CV | s = −0.026 d1 − 0.406 d2 − 0.540 d3 − 0.735 d4 − 0.021 d5 − 0.043 d6 |
| PT-MetaD | 79 replicas, 300–450 K, NPT, 50 ns each, exchange every 1000 steps; all replicas start from the same equilibrated 310 K structure (`npt.gro`) |
| Metadynamics | well-tempered, height 3.0 kJ/mol, σ 0.02, bias factor 8, pace 100 |
| Reweighting | w = exp(V/k_BT) of the bias of the 310 K replica (replica 06) |

## Workflow

Paths and parameters come from two files you copy and edit once:
`config/hpc.env` (HPC steps) and `config/analysis.yaml` (analysis steps).
See [docs/directory_layout.md](docs/directory_layout.md) for where everything
lives on Leonardo and on your computer.

### On Leonardo (simulations)

```bash
export HPC_ENV=$WORK/saa1-76/hpc.env          # your copy of config/hpc.env
cd ~/saa1-76-ptmetad                           # this repository
source $HPC_ENV; SB="sbatch -A $SLURM_ACCOUNT -p $SLURM_PARTITION --export=ALL,HPC_ENV=$HPC_ENV,HPC_SCRIPTS=$PWD/hpc"
```

| Step | What | Command |
|------|------|---------|
| H0 | pdb2gmx → box → water → ions → EM → 100 ps NVT → 100 ps NPT (`npt.gro`); .tpr of the 20 ns runs if `md_310/500.mdp` exist | `$SB hpc/00_setup_system.slurm` |
| H1 | 20 ns at 310 K and 500 K | `$SB,RUN=md_310 hpc/01_run_md.slurm` (and `md_500`) |
| H2 | HLDA descriptors (plumed driver) | `bash hpc/02_descriptors.sh` |
| A1 | HLDA coefficients → COMBINE line | `python scripts/01_hlda.py --config $ANALYSIS_DIR/analysis.yaml` |
| H3 | 79 replica folders (mdp, plumed.dat, tpr) | `bash hpc/03_prepare_replicas.sh` |
| H4/H5 | PT-MetaD, chained 24 h jobs, restart from checkpoint | `bash hpc/05_submit_chain.sh 3` |
| H6 | extend all replicas (topol_N.tpr) | `bash hpc/06_extend.sh topol_3.tpr topol_4.tpr 10000` then `bash hpc/05_submit_chain.sh 1 topol_4.tpr` |
| H7 | energies, demux, COLVARs.dat, protein trajectories → `analysis/data/` | `bash hpc/07_collect_for_analysis.sh` |

### Analysis (Leonardo or your computer)

```bash
./run_analysis.sh $ANALYSIS_DIR/analysis.yaml          # all steps 1-10
./run_analysis.sh $ANALYSIS_DIR/analysis.yaml 4 4      # only the FES
```

| Step | Script | Paper figure | Replaces |
|------|--------|--------------|----------|
| 1 | `01_hlda.py` | Table 1, S1b | 2_class_HLDA.py |
| 2 | `02_exchange_diagnostics.py` | S2, S3, S4 | pe.py, pe_all.py, diffusion.py, num_round_trips…py, comb_CV_plot.py |
| 3 | `03_match_colvar.py` | – | manual modi_COLVAR.6 |
| 4 | `04_fes.py` | 1a, 1b, S5–S7 | 1d_FES-final.py, 2d_FES.py |
| – | MEPSA on `2D_FES_*.dat` (manual) → minimum windows in `analysis.yaml` | 1a, 1b | |
| 5 | `05_select_minima.py` | 1c | select-conformers.py |
| 6 | `06_minima_cvs.py` | 2a, 2c, 2d, 4 | plumed-1..13/ref.dat, calculate_averages.py, plotting-02.py, av_std.py |
| 7 | `07_sasa.py` | 3, S8–S11 | sasa.py, sasa-total.py, bars_*.py, lines_with_ref.py, av_with_ref.py |
| 8 | `08_contact_maps.py` | – | SASA_readme.txt |
| 9 | `09_secondary_structure.py` | 2b, 2f, 4b, 4f, 5 | ss_analysis.py |
| 10 | `10_resample.py` | – | resample-2.py |

Every step checks its inputs, stops with a clear message on error, and can be
re-run: steps 5–8 skip finished minima (`--force` redoes them).
`docs/migration.md` lists every difference from the original scripts.

## Reproducing the published numbers

The defaults in `config/analysis.yaml` reproduce the published analysis:
same weights, bins (30), equilibration cut (100 frames), frames `[eq:-1]`,
left-edge bin positions, 1e-10 floor for empty bins in 1D, minimum windows,
plain averages over the selected frames, `gmx sasa` on all frames of each
minimum (group 2 = Protein), and first-frame total SASA in the bar plots
(`sasa.total_from: mean` uses the frame average instead). The
tests in `tests/test_equivalence.py` compare the new code with the original
formulas line by line.

## Citation

Please cite the paper above (see `CITATION.cff`).

## License

MIT, see `LICENSE`.
