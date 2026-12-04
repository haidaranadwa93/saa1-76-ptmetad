"""Run all ten analysis steps on a tiny synthetic data set.

GROMACS and PLUMED are replaced by small stand-in programs that write files
of the right format, so this checks the plumbing (paths, file names, column
numbers, plots), not the physics. Needs mdtraj.
"""
import os
import subprocess
import textwrap
from pathlib import Path

import numpy as np
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
md = pytest.importorskip("mdtraj")

N_RES, N_FRAMES = 10, 400

FAKE_GMX = textwrap.dedent("""\
    #!/usr/bin/env python3
    import sys, shutil
    a = sys.argv[1:]; sub = a[0]
    def opt(k): return a[a.index(k) + 1] if k in a else None
    sys.stdin.read()
    if sub == "trjconv":
        out = opt("-o")
        if out.endswith(".pdb"):
            shutil.copy("{ref}", out)
        else:
            open(out, "w").write("fake xtc")
    elif sub == "sasa":
        open(opt("-o"), "w").write("# sasa\\n@ title\\n0 40.5\\n10 41.5\\n")
        open(opt("-tv"), "w").write("# vol\\n0 12.0\\n10 12.1\\n")
        with open(opt("-or"), "w") as f:
            f.write("# per residue\\n")
            for r in range(1, {n_res} + 1):
                f.write(f"{{r}} {{0.3 + 0.01 * r:.3f}} 0.01\\n")
    elif sub == "mdmat":
        open(opt("-mean"), "w").write("xpm"); open(opt("-no"), "w").write("xvg")
    elif sub == "xpm2ps":
        open(opt("-o"), "w").write("eps")
    else:
        sys.exit("fake gmx: unsupported " + sub)
""")

FAKE_PLUMED = textwrap.dedent("""\
    #!/usr/bin/env python3
    import re, sys
    a = sys.argv[1:]
    text = open(a[a.index("--plumed") + 1]).read()
    out = re.search(r"^PRINT.*FILE=(\\S+)", text, re.M).group(1)
    with open(out, "w") as f:
        f.write("#! FIELDS time a1 a2 a3 cm1 cm2 cm3 d1 d2 d3 comb rmsd alpha rg\\n")
        for t in range(3):
            f.write(" ".join(str(t + 0.1 * c) for c in range(14)) + "\\n")
""")


def ala_pdb(path):
    lines, k = [], 1
    for r in range(1, N_RES + 1):
        for name, el in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C")):
            x, y, z = 3.8 * r + k * 0.3, (k % 3) * 1.1, (k % 5) * 0.7
            lines.append(f"ATOM  {k:5d} {name:<4} ALA A{r:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}")
            k += 1
    path.write_text("\n".join(lines) + "\nEND\n")


def make_dataset(d: Path):
    rng = np.random.default_rng(0)
    (d / "inputs/plumed").mkdir(parents=True)
    ala_pdb(d / "inputs/ref.pdb")
    for i in (1, 2, 3):
        (d / f"inputs/a-helix-{i}.pdb").write_text((d / "inputs/ref.pdb").read_text())
    for f in (ROOT / "inputs/plumed").iterdir():
        (d / "inputs/plumed" / f.name).write_text(f.read_text())

    for state, mu in (("native", 1.0), ("unfolded", 0.2)):
        p = d / f"data/hlda/{state}"; p.mkdir(parents=True)
        x = rng.normal(mu, 0.1 + 0.05 * np.arange(7), (300, 7))
        np.savetxt(p / "COLVAR", np.column_stack([np.arange(300), x]), header="FIELDS ...", comments="#! ")

    (d / "data/energy").mkdir(parents=True)
    for i in range(4):
        e = rng.normal(-5e5 + 2e3 * i, 400, 500)
        np.savetxt(d / f"data/energy/pe_{i:02d}.xvg", np.column_stack([np.arange(500), e]),
                   header="@ title", comments="")
    (d / "data/demux").mkdir(parents=True)
    perm = np.array([rng.permutation(4) for _ in range(300)])
    t = np.arange(300) * 2.0
    np.savetxt(d / "data/demux/replica_temp.xvg", np.column_stack([t, perm]))
    np.savetxt(d / "data/demux/replica_index.xvg", np.column_stack([t, np.argsort(perm, axis=1)]))

    r6 = d / "data/replica_06"; r6.mkdir(parents=True)
    comb = np.concatenate([rng.normal(-12, 1, N_FRAMES // 2), rng.normal(-4, 1, N_FRAMES // 2)])
    alpha = 55 + 3.5 * comb + rng.normal(0, 1, N_FRAMES)
    times = np.arange(N_FRAMES * 10 + 1) * 1.0            # COLVAR every 1 ps
    comb_ps = np.interp(times, np.arange(N_FRAMES) * 10.0, comb)
    bias = np.clip(40 + 3 * comb_ps, 0, None)
    with open(r6 / "COLVAR.6", "w") as f:
        f.write("#! FIELDS time alpha_1 alpha_2 alpha_3 CM.1 CM.2 CM.3 comb ptmetad.bias\n")
        for ti, c, b in zip(times, comb_ps, bias):
            f.write(f" {ti:.3f} 1 2 3 0.1 0.2 0.3 {c:.5f} {b:.5f}\n")
    top = md.load(str(d / "inputs/ref.pdb")).topology
    xyz = rng.normal(0, 1, (N_FRAMES, top.n_atoms, 3)).astype(np.float32)
    trj = md.Trajectory(xyz, top, time=np.arange(N_FRAMES) * 10.0)
    trj.save_xtc(str(r6 / "traj_comp_06.xtc")); trj.save_xtc(str(r6 / "traj_protein_06.xtc"))
    (r6 / "topol_4.tpr").write_text("fake tpr")
    np.savetxt(d / "data/COLVARs.dat", np.column_stack([
        np.arange(N_FRAMES), np.ones((N_FRAMES, 6)), comb, rng.normal(0.5, 0.1, N_FRAMES),
        alpha, rng.normal(1.5, 0.05, N_FRAMES)]), header="FIELDS", comments="#! ")
    (d / "data/ss").mkdir()
    trj[:20].save_xtc(str(d / "data/ss/traj-300.xtc")); trj[20:40].save_xtc(str(d / "data/ss/traj-450.xtc"))


def make_config(d: Path, bindir: Path):
    cfg = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())
    cfg["software"] = {"gmx": str(bindir / "gmx"), "plumed": str(bindir / "plumed")}
    cfg["plots"]["dpi"] = 50
    cfg["hlda"]["check_template"] = "inputs/plumed/ptmetad.dat.in"
    cfg["replicas"].update(n_replicas=4, pe_group_size=2, target_replica=1, target_temperature_index=1)
    cfg["colvar"]["ptmetad_colvar"] = "data/replica_06/COLVAR.6"
    cfg["colvar"]["equilibration_frames"] = 10
    cfg["fes"]["time_checkpoints_ns"] = [1, 2, 3, 4]
    cfg["pathways"] = {"hlda": {"minima": {
        1: {"alpha": [0, 30], "comb": [-14, -10]},
        2: {"alpha": [30, 60], "comb": [-6, -2]},
        3: {"alpha": [90, 99], "comb": [0, 1]}}}}        # empty on purpose
    cfg["sasa"].update(hydrophobic_residues=list(range(1, N_RES + 1)), regions={"APR": [2, 3, 4]})
    cfg["secondary_structure"]["trajectories"] = {"300": "data/ss/traj-300.xtc", "450": "data/ss/traj-450.xtc"}
    cfg["resample"].update(n_frames=25, output="results/resample/w.pdb")
    (d / "analysis.yaml").write_text(yaml.safe_dump(cfg, sort_keys=False))
    return d / "analysis.yaml"


def test_all_steps(tmp_path):
    bindir = tmp_path / "bin"; bindir.mkdir()
    make_dataset(tmp_path)
    (bindir / "gmx").write_text(FAKE_GMX.format(ref=tmp_path / "inputs/ref.pdb", n_res=N_RES))
    (bindir / "plumed").write_text(FAKE_PLUMED)
    for f in bindir.iterdir():
        f.chmod(0o755)
    config = make_config(tmp_path, bindir)

    env = dict(os.environ, PATH=f"{bindir}:{os.environ['PATH']}")
    res = subprocess.run(["bash", str(ROOT / "run_analysis.sh"), str(config)], env=env,
                         capture_output=True, text=True)
    print(res.stdout[-4000:], res.stderr[-4000:])
    assert res.returncode == 0

    r = tmp_path / "results"
    expected = [
        "hlda/combine_line.dat", "hlda/eigenvalues.dat",
        "exchange/pe.png", "exchange/pe_2.png", "exchange/round_trips.png", "exchange/CV_rep_1.png",
        "colvar/modi_COLVAR.6", "fes/comb_FES.png", "fes/comb_FES_over_time.png",
        "fes/2D_FES_alpha_comb.dat", "fes/2D_FES_alpha_rg.png",
        "minima/hlda/minimum_01/filtered_frames.ndx", "minima/hlda/final_COLVARs.dat",
        "minima/hlda/plot_alpha_rmsd.png", "sasa/hlda/total_and_hydrophobic_sasa_plot.png",
        "sasa/hlda/sasa_APR_plot.png", "sasa/hlda/vol_minimum1.xvg", "sasa/hlda/sasa_summary.dat",
        "sasa/hlda/minimum_averages_with_ref.dat", "contact_maps/hlda/minimum_2.eps",
        "secondary_structure/ss_population_plot_over_temperature.png", "resample/w.pdb",
        "secondary_structure/hlda_ss_population_plot_over_minima.png", "hlda/hlda_weights.png",
    ]
    missing = [e for e in expected if not (r / e).exists()]
    assert not missing, missing
    assert len(np.loadtxt(r / "colvar/modi_COLVAR.6")) == N_FRAMES
    final = np.loadtxt(r / "minima/hlda/final_COLVARs.dat")
    assert final.shape == (3, 14) and list(final[:, 0]) == [0, 1, 2]   # ref + 2 minima
