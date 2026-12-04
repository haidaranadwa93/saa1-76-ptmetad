# Where things live

Three places, three roles:

| Place | Holds | Backed up | Size |
|-------|-------|-----------|------|
| GitHub (this repository) | code, templates, configuration templates, docs | yes (git history) | MB |
| Leonardo `$HOME` / `$WORK` | the repository clone; inputs; simulations; analysis | `$HOME` only | GB–TB |
| Your computer | the repository clone; a copy of `analysis/` | your own backups | GB |

## On Leonardo

```
$HOME/saa1-76-ptmetad/              <- git clone of this repository (code only)

$WORK/saa1-76/                      <- the project ($PROJECT_DIR in hpc.env)
├── hpc.env                         <- your copy of config/hpc.env
├── inputs/                         <- see inputs/README.md
│   ├── structures/  topology/  mdp/  plumed/
│   └── temperatures.dat
├── setup/                          <- H0, H1: topol.top, em, nvt, npt (npt.gro = replica start), md_310, md_500
├── ptmetad/                        <- H3-H6
│   ├── start_frames/               <- 79 start structures
│   ├── replica_00/ … replica_78/   <- tpr, plumed.dat, HILLS.*, COLVAR.*, traj_comp.xtc, state.cpt
│   └── logs/                       <- SLURM output of the PT-MetaD jobs
└── analysis/                       <- everything the analysis needs (small)
    ├── analysis.yaml               <- your copy of config/analysis.yaml
    ├── inputs/                     <- links made by H7 (ref.pdb, a-helix-*.pdb, plumed/, temperatures.dat)
    ├── data/                       <- H2 + H7: hlda/, energy/, demux/, replica_06/, ss/, COLVARs.dat
    └── results/                    <- written by run_analysis.sh
```

Why this split (CINECA storage rules):

- `$HOME` (50 GB, backed up daily): the code. Small, and safe to lose
  nothing.
- `$WORK` (1 TB per project, shared with collaborators, not backed up): the
  simulations and the analysis. Data stays for the life of the ISCRA project,
  so copy what you want to keep before the project ends.
- `$SCRATCH` (no quota, files older than 40 days are deleted): only for
  temporary files. Do not run the production there.
- Check usage with `cindata`.

## On your computer

```
~/projects/saa1-76-ptmetad/         <- git clone (the same repository)
~/data/saa1-76/analysis/            <- copy of $WORK/saa1-76/analysis (NOT inside the repository)
```

Copy the analysis folder (a few GB: COLVARs, energies, the 310 K trajectory
and five protein trajectories; no replica checkpoints or full-system
trajectories):

```bash
rsync -avL --progress \
      <user>@login.leonardo.cineca.it:/leonardo_work/<ACCOUNT>/<user>/saa1-76/analysis/ \
      ~/data/saa1-76/analysis/
```

`-L` copies the files the links point to (H7 uses links). Use the same path
as `echo $WORK` shows on Leonardo, and log in with your usual 2-factor
method first.

Then:

```bash
cd ~/projects/saa1-76-ptmetad
conda activate saa-ptmetad
# in ~/data/saa1-76/analysis/analysis.yaml set:  software: {gmx: gmx, plumed: plumed}
./run_analysis.sh ~/data/saa1-76/analysis/analysis.yaml
```

Steps 1-4 and 9-10 need only Python. Steps 5-8 call GROMACS (`trjconv`,
`sasa`, `mdmat`) and PLUMED (`driver`): install them locally (e.g. `conda
install -c conda-forge gromacs plumed`) or run those steps on Leonardo.

## What never goes into git

Trajectories (`.xtc`, `.trr`), checkpoints (`.cpt`), run inputs (`.tpr`),
energies (`.edr`), HILLS/COLVAR, `.xvg`, results and figures. `.gitignore`
blocks them. Archive the data that supports the paper on Zenodo (COLVAR,
HILLS, the 310 K trajectory, the minimum structures) and put the DOI in the
README.
