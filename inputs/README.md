# Input files

Only the PLUMED inputs in `plumed/` are part of the repository. Put the other
files in your project's `inputs/` folder on Leonardo (`$INPUT_DIR` in
`hpc.env`); small text files (structures, mdp, topology without the force
field) may also be committed here if you want them on GitHub.

| File | Needed by | Notes |
|------|-----------|-------|
| `structures/saa1-76.pdb` | H0 | 4IP9 chain without residues 77–104, heavy atoms only (607 atoms) |
| `structures/ref.pdb` | H2, H3, H7, analysis | native structure, protein atoms 1–1152 in topology order |
| `structures/a-helix-1.pdb`, `-2`, `-3` | H2, H3, H7, analysis | only the residues of helix I, II, III (used by MOLINFO + ALPHARMSD) |
| `topology/charmm36-jul2020.ff/` | H0, H3 | force-field folder (download from the MacKerell lab; do not commit) |
| `mdp/ions.mdp`, `em.mdp`, `nvt_310.mdp`, `npt.mdp` | H0 | equilibration: EM → 100 ps NVT → 100 ps NPT |
| `mdp/md_310.mdp`, `md_500.mdp` | H0, H1 | the two 20 ns runs for HLDA (**not provided yet**) |
| `mdp/nvt_500.mdp` | – | provided; not used by the scripts (what was it for?) |
| `mdp/remd.mdp` | H3 | PT-MetaD run; write `@TEMP@` where the temperature goes (`ref_t`, `gen_temp`) |
| `temperature_79.dat` | H3, H7, analysis | one line per replica: `00 300` … `78 450` |
| `npt.gro` (310 K) | H3 | start structure of all 79 replicas; copy it to `$SETUP_DIR/npt.gro` (or set `START_GRO`) |
| `plumed/ptmetad.dat.in` | H3 | your published `plumed_temp.dat`, with `TEMP=temp` → `TEMP=@TEMP@` |

## Placeholders

The old scripts replaced `TEMP` (mdp) and `temp` (PLUMED) with `sed`; the
lowercase `temp` also matched other words. The new scripts replace `@TEMP@`
only, and only outside comment lines:

```
; remd.mdp
ref_t     = @TEMP@  @TEMP@
gen_temp  = @TEMP@
```
```
# ptmetad.dat.in
ptmetad: METAD ARG=comb PACE=100 HEIGHT=3.0 SIGMA=0.02 FILE=HILLS BIASFACTOR=8 TEMP=@TEMP@
```

## Check the PLUMED files against your originals

`plumed/*.dat*` were rebuilt from the files you used (descriptors_*.txt,
plumed-ref.dat, plumed-1..13.dat) and the METAD line of the paper. Before the
first run, compare them with your originals, ignoring comments:

```bash
diff <(grep -v '^#' inputs/plumed/minimum_cvs.dat.in | sed '/^$/d') \
     <(grep -v -e '^#' -e RESTART -e ENERGY old/plumed-1.dat | sed '/^$/d')
diff <(grep -v '^#' inputs/plumed/ptmetad.dat.in | sed '/^$/d') \
     <(grep -v '^#' old/plumed_temp.dat | sed 's/TEMP=temp/TEMP=@TEMP@/' | sed '/^$/d')
```

Only `FILE=`, the removed `RESTART` and the unused `energy: ENERGY` line should
differ for the analysis files. For `ptmetad.dat.in`, keep **your** file if
anything else differs (e.g. the PRINT stride): the analysis expects column 7 =
comb and column 8 = ptmetad.bias in `COLVAR.6`.
