"""Regression tests for approved spec-change themes in mlmm-toolkit."""

from __future__ import annotations

import sys
import textwrap
from copy import copy
from pathlib import Path
from types import SimpleNamespace

import click
import numpy as np
import pytest
import torch
import yaml

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="mlmm requires Python >= 3.12",
)


# ---------------------------------------------------------------------------
# Theme 1: RedundantCoords svd_inv squared threshold + LinearBend rigid cleanup
# ---------------------------------------------------------------------------
def test_redundant_coords_preserves_soft_physical_modes_between_thresh_and_sq():
    from pysisyphus.intcoords.RedundantCoords import RedundantCoords

    n_c = 20
    atoms = []
    coords = []
    cc_x = 2.40
    cc_z = 1.65
    ch = 2.05
    for i in range(n_c):
        x = i * cc_x
        z = cc_z if (i % 2 == 1) else 0.0
        atoms.append("C")
        coords.append([x, 0.0, z])
        sign = 1.0 if (i % 2 == 1) else -1.0
        atoms.extend(["H", "H"])
        coords.append([x, ch * 0.82, z + sign * ch * 0.57])
        coords.append([x, -ch * 0.82, z + sign * ch * 0.57])
        if i == 0:
            atoms.append("H")
            coords.append([x - ch * 0.82, 0.0, z - ch * 0.57])
        if i == n_c - 1:
            atoms.append("H")
            coords.append([x + ch * 0.82, 0.0, z + sign * ch * 0.57])

    rc = RedundantCoords(atoms, np.asarray(coords, dtype=float))
    B = rc.B_prim
    G = B @ B.T
    w = np.linalg.eigvalsh(G)
    dof = 3 * len(atoms) - 6
    phys_w = w[-dof:]
    assert phys_w[0] < rc.svd_inv_thresh
    assert phys_w[0] > rc.svd_inv_thresh ** 2

    _, U = np.linalg.eigh(G)
    soft_q = U[:, -dof]
    f_cart = B.T @ soft_q
    f_cart /= np.linalg.norm(f_cart)
    f_int = rc.transform_forces(f_cart)
    assert float(np.max(np.abs(f_int))) > 1e-2


# ---------------------------------------------------------------------------
# Theme 2: mm-parm restores phosaa19SB OP LJ and CC-NA-P-OP without CMAP duplication
# ---------------------------------------------------------------------------
def test_mm_parm_restores_phosaa19sb_terms_without_duplicating_cmaps(tmp_path):
    import shutil
    from mlmm.workflows import mm_parm

    # Must NOT reload frcmod.ff19SB or frcmod.phosaa19SB (both carry CMAP sections).
    assert "loadamberparams frcmod.ff19SB" not in mm_parm.LEAPRC_LINES
    assert "loadamberparams frcmod.phosaa19SB" not in mm_parm.LEAPRC_LINES
    assert f"loadamberparams {mm_parm.FF19SB_LJ_FRCMOD_NAME}" == mm_parm.LEAPRC_LINES[-1]
    assert "OP 16.00" in mm_parm.FF19SB_LJ_FRCMOD
    assert "1.7493  0.2100" in mm_parm.FF19SB_LJ_FRCMOD
    assert "CC-NA-P -OP" in mm_parm.FF19SB_LJ_FRCMOD

    if shutil.which("tleap") is not None:
        import parmed

        def _build(name: str, lines: list[str], seq: str):
            work = tmp_path / name
            work.mkdir()
            (work / mm_parm.FF19SB_LJ_FRCMOD_NAME).write_text(mm_parm.FF19SB_LJ_FRCMOD)
            (work / "leap.in").write_text(
                "\n".join([*lines, f"m = sequence {{ {seq} }}", "saveamberparm m m.parm7 m.rst7", "quit", ""])
            )
            assert mm_parm.run(["tleap", "-f", "leap.in"], cwd=work, logfile=work / "leap.log") == 0
            top = parmed.load_file(str(work / "m.parm7"))
            return (
                [(a.type, round(a.rmin, 4), round(a.epsilon, 4), round(a.charge, 5)) for a in top.atoms],
                sorted(
                    (d.atom1.idx, d.atom2.idx, d.atom3.idx, d.atom4.idx,
                     round(d.type.per, 4), round(d.type.phi_k, 5), round(d.type.phase, 4))
                    for d in top.dihedrals
                ),
                len(top.cmaps),
            )

        seq = "NALA SEP TPO PTR S1P T1P Y1P H1D H2D H1E H2E CVAL"
        own = _build("own", mm_parm.LEAPRC_LINES[:2], seq)
        full = _build("full", mm_parm.LEAPRC_LINES, seq)
        assert full == own
        assert full[2] == 10


# ---------------------------------------------------------------------------
# Theme 3: all auto-runs define-layer when input PDB has unlayered B-factors
# ---------------------------------------------------------------------------
def test_all_auto_runs_define_layer_for_unlayered_crystal_bfactors(tmp_path, monkeypatch):
    from _all_stub_harness import run_all
    from mlmm.workflows import all as _all

    define_calls = []
    real_define = _all._define_layers

    def spy_define(**kwargs):
        define_calls.append(kwargs)
        return real_define(**kwargs)

    monkeypatch.setattr(_all, "_define_layers", spy_define)

    # Crystal B-factors (33.5, 42.1) are not valid 0/10/20 layer encodings.
    run = run_all(
        tmp_path, monkeypatch,
        frames=(0.0, 2.0),
        model_pdb=True,
        bfactors=(33.5, 42.1),
    )
    assert run.result.exit_code == 0, run.result.output
    assert len(define_calls) >= 1, "define-layer must auto-run for unlayered crystal B-factors"
    assert "honoring input PDB B-factor layer encoding" not in run.result.output


# ---------------------------------------------------------------------------
# Theme 4: path-search preserves outer conformer endpoints without bond changes
# ---------------------------------------------------------------------------
def test_path_search_preserves_outer_endpoints_without_bond_changes(tmp_path, monkeypatch):
    from mlmm.workflows import path_search

    class FakeGeom(SimpleNamespace):
        def copy(self):
            return copy(self)

    def make_geom(x_shift: float, energy: float):
        return FakeGeom(
            coords3d=np.array([[x_shift, 0.0, 0.0], [x_shift + 2.0, 0.0, 0.0]]),
            energy=energy,
            set_calculator=lambda _c: None,
        )

    gA = make_geom(0.0, 0.0)
    gMidL = make_geom(0.5, 0.02)
    gHei = make_geom(1.0, 0.10)
    gMidR = make_geom(1.5, 0.03)
    gB = make_geom(2.0, -0.01)

    coarse = SimpleNamespace(
        images=[gA, gMidL, gHei, gMidR, gB],
        energies=[0.0, 0.02, 0.10, 0.03, -0.01],
        hei_idx=2,
        is_converged=True,
    )
    refined = SimpleNamespace(
        images=[gMidL, gHei, gMidR],
        energies=[0.02, 0.10, 0.03],
        hei_idx=1,
        is_converged=True,
    )
    monkeypatch.setattr(path_search, "_run_mep_between", lambda *_a, **_k: coarse)
    monkeypatch.setattr(path_search, "_refine_between", lambda *_a, **_k: refined)
    monkeypatch.setattr(path_search, "_optimize_single", lambda g, *_a, **_k: (g, True))
    bond_answers = iter([True, True, False, False])
    monkeypatch.setattr(
        path_search, "_has_bond_change", lambda *_a, **_k: (next(bond_answers), "C1-C2")
    )

    captured_parts = []

    def fake_stitch(parts, **_kwargs):
        captured_parts.extend(parts)
        imgs = [img for p_imgs, _ in parts for img in p_imgs]
        enes = [e for _, p_enes in parts for e in p_enes]
        return imgs, enes

    monkeypatch.setattr(path_search, "_stitch_paths", fake_stitch)

    result = path_search._build_multistep_path(
        gA, gB, None,
        geom_cfg={}, gs_cfg={}, stopt_cfg={}, single_opt_kind="lbfgs",
        single_opt_cfg={}, bond_cfg={},
        search_cfg={"max_depth": 3, "stitch_rmsd_thresh": 1e-4, "bridge_rmsd_thresh": 1e-4},
        refine_mode_kind="peak", out_dir=tmp_path, ref_pdb_path=None, depth=0,
        seg_counter=[0], branch_tag="pair_00", mep_mode_kind="gsm",
        calc_cfg={}, dmf_cfg={},
    )
    assert len(captured_parts) == 3
    assert captured_parts[0][0] == [gA]
    assert captured_parts[2][0] == [gB]
    assert result.images[0] is gA
    assert result.images[-1] is gB


# ---------------------------------------------------------------------------
# Theme 5: Strict atomic composition validation for all catalog residues + HXT
# ---------------------------------------------------------------------------
def _make_pdb_structure(residue_specs):
    import io
    from Bio import PDB

    lines = []
    serial = 1
    for resseq, resname, atoms in residue_specs:
        for aname, elem in atoms:
            lines.append(
                f"ATOM  {serial:>5} {aname:<4} {resname:>3} A{resseq:>4}    "
                f"{serial * 1.1:>8.3f}{resseq * 5.0:>8.3f}{0.0:>8.3f}  1.00  0.00          {elem:>2}\n"
            )
            serial += 1
    lines.append("END\n")
    return PDB.PDBParser(QUIET=True).get_structure("test", io.StringIO("".join(lines)))


def test_residue_catalog_and_compositions_aligned_with_p2r():
    from mlmm.core.residue_data import (
        AMINO_ACIDS,
        AMINO_ACID_COMPOSITIONS,
        TERMINAL_RESNAME_BASE,
    )

    for excluded in ("SEC", "PYL", "CSO", "CSX", "LLP"):
        assert excluded not in AMINO_ACIDS
    for resname in AMINO_ACIDS:
        base = TERMINAL_RESNAME_BASE.get(resname, resname)
        if base in {"NTER", "CTER"}:
            continue
        assert base in AMINO_ACID_COMPOSITIONS, f"Missing composition for {resname}"


def test_strict_residue_composition_and_hxt_correction():
    from mlmm.workflows.charge_prep import infer_present_terminal_cap_ids
    from mlmm.workflows.extract import compute_charge_summary

    asp_atoms = [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB2", "H"), ("HB3", "H"), ("CG", "C"), ("OD1", "O"), ("OD2", "O"),
    ]
    ash_atoms = [*asp_atoms, ("HD2", "H")]

    s_bad = _make_pdb_structure([(1, "ASP", ash_atoms)])
    ids_bad = {r.get_full_id() for r in s_bad.get_residues()}
    with pytest.raises(click.BadParameter, match="ASP.*observed C4H5NO3, expected C4H4NO3"):
        compute_charge_summary(s_bad, ids_bad, set())
    assert compute_charge_summary(s_bad, ids_bad, set(), ligand_charge="ASP:0")["total_charge"] == 0.0

    ala_cooh = [
        ("N", "N"), ("H", "H"), ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("OXT", "O"), ("HXT", "H"), ("CB", "C"), ("HB1", "H"), ("HB2", "H"), ("HB3", "H"),
    ]
    s_cooh = _make_pdb_structure([(1, "ALA", ala_cooh)])
    ids_cooh = {r.get_full_id() for r in s_cooh.get_residues()}
    ncap, ccap = infer_present_terminal_cap_ids(s_cooh, ids_cooh)
    assert ccap == set()
    res = compute_charge_summary(s_cooh, ids_cooh, set(), keep_ncap_ids=ncap, keep_ccap_ids=ids_cooh)
    assert res["protein_charge"] == 0.0
    assert res["terminal_corrections"] == []


# ---------------------------------------------------------------------------
# Theme 6: Mass-weighted metric unification & microiteration mode tracking
# ---------------------------------------------------------------------------
def test_ts_reference_mode_uses_mass_weighted_metric_over_soft_positive_mode():
    from pysisyphus.Geometry import Geometry
    from pysisyphus.normal_modes import _mw_mode_to_cart, _safe_masses_amu
    from pysisyphus.constants import AMU2AU
    from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer
    from mlmm.workflows.tsopt import _mode_overlap_with_cartesian

    atoms = ("N", "H", "H", "H", "N", "H", "H", "H")
    coords = np.array([
        [0.0, 0.0, 0.0], [1.9, 0.0, 0.0], [-0.95, 1.65, 0.0], [-0.95, -1.65, 0.0],
        [6.0, 0.0, 0.0], [7.9, 0.0, 0.0], [5.05, 0.0, 1.65], [5.05, 0.0, -1.65],
    ], dtype=float)
    geom = Geometry(atoms=atoms, coords=coords.ravel(), freeze_atoms=[5, 6])

    active_atoms = [0, 1, 2, 3, 4, 7]
    masses_amu = _safe_masses_amu(geom.atomic_numbers)
    m_act = np.repeat(masses_amu[active_atoms], 3)
    m_sqrt = np.sqrt(m_act)

    n = len(active_atoms) * 3
    q_rxn = np.zeros(n)
    q_rxn[2] = -3.0 / np.sqrt(masses_amu[0])
    q_rxn[5] = q_rxn[8] = q_rxn[11] = 1.0 / np.sqrt(masses_amu[1])
    u_trans = np.zeros(n)
    u_trans[[2, 5, 8, 11]] = m_sqrt[[2, 5, 8, 11]]
    u_trans /= np.linalg.norm(u_trans)
    q_rxn = m_sqrt * q_rxn
    q_rxn -= (q_rxn @ u_trans) * u_trans
    q_rxn /= np.linalg.norm(q_rxn)

    basis = np.eye(n)
    basis[:, 0] = q_rxn
    basis[:, 1] = u_trans
    Q, _ = np.linalg.qr(basis)
    eigs_mw = np.full(n, 0.1)
    eigs_mw[0] = -0.02
    eigs_mw[1] = 1e-4
    H_mw = (Q * eigs_mw) @ Q.T
    H_act = (H_mw * m_sqrt[:, None]) * m_sqrt[None, :]
    H_act = 0.5 * (H_act + H_act.T)

    w_u, V_u = np.linalg.eigh(H_act)
    q0_full = np.zeros(len(atoms) * 3)
    for loc_i, atom_i in enumerate(active_atoms):
        q0_full[3 * atom_i:3 * atom_i + 3] = Q[3 * loc_i:3 * loc_i + 3, 0]
    c0_full = np.asarray(
        _mw_mode_to_cart(
            torch.as_tensor(q0_full, dtype=torch.float64),
            torch.as_tensor(masses_amu * AMU2AU, dtype=torch.float64),
        ),
        dtype=float,
    )
    c0_act = np.concatenate([c0_full[3 * i:3 * i + 3] for i in active_atoms])
    c0_act /= np.linalg.norm(c0_act)

    assert w_u[int(np.argmax(np.abs(V_u.T @ c0_act)))] > 0.0

    opt = RSPRFOptimizer(geom, reference_mode=c0_full, dump=False)
    ov_mw = opt._metric_overlaps(V_u, c0_act)
    selected = opt._select_initial_reference_root(w_u, ov_mw)
    assert selected == 0
    assert w_u[selected] < 0.0

    modes_t = torch.as_tensor(Q.T, dtype=torch.float64)
    assert _mode_overlap_with_cartesian(modes_t, 0, masses_amu, active_atoms, c0_full) == pytest.approx(1.0, abs=1e-12)
    assert _mode_overlap_with_cartesian(modes_t, 1, masses_amu, active_atoms, c0_full) == pytest.approx(0.0, abs=1e-12)


def test_microiter_normal_convergence_matches_followed_reaction_mode():
    """On normal Cartesian microiteration completion, record_plateau_target_mode selects the followed mode."""
    from pysisyphus.Geometry import Geometry
    from pysisyphus.tsoptimizers.RSPRFOptimizer import RSPRFOptimizer
    from mlmm.workflows.tsopt import _matching_optimizer_mode_index

    # 3-atom system: atoms 0,1 are macro (ML); atom 2 is movable MM.
    coords = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [10.0, 0.0, 0.0]], dtype=float)
    geom = Geometry(atoms=("C", "C", "O"), coords=coords.ravel(), freeze_atoms=[2])
    # Reference mode along x of atom 0-1 stretch.
    ref_full = np.array([-1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]) / np.sqrt(2.0)
    opt = RSPRFOptimizer(geom, reference_mode=ref_full, dump=False)
    # Simulate macro optimizer's active DOFs (atoms 0,1 -> 6 DOFs) after geometry.freeze_atoms is restored.
    opt._using_active_dofs = True
    opt._active_dof_indices = np.arange(6, dtype=int)
    geom.freeze_atoms = []

    # Final full PHVA has 2 imaginary modes: mode 0 on MM atom 2 (-500 cm^-1), mode 1 on ML stretch (-200 cm^-1).
    freqs = np.array([-500.0, -200.0, 100.0])
    modes = torch.zeros((3, 9), dtype=torch.float64)
    modes[0, 6] = 1.0  # MM-only imaginary mode (lowest)
    modes[1, 0] = -1.0 / np.sqrt(2.0)
    modes[1, 3] = 1.0 / np.sqrt(2.0)
    modes[2, 1] = 1.0
    proj_info = {"active_atoms": [0, 1, 2], "source": "tsopt_exact"}

    opt.record_plateau_target_mode(freqs, modes, proj_info, hessian_size=6)
    proj_info["source"] = "optimizer_terminal_exact_phva"

    matched = _matching_optimizer_mode_index(opt, freqs, proj_info, 5.0)
    assert matched == 1
    assert opt._last_exact_target_mode_is_negative is True


# ---------------------------------------------------------------------------
# Theme 7: mlmm DFT energy diagrams use ML(DFT)/MM total energy
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("frames", [(0.0, 2.0), (1.0,)], ids=["mep", "ts_only"])
def test_dft_diagrams_plot_ml_dft_mm_total_energy(tmp_path, monkeypatch, frames):
    import subprocess
    from _all_stub_harness import dft_energy, option, read_frame, run_all

    AU2KCAL = 627.509474
    def wrap():
        stub = subprocess.run

        def add_mm_term(cmd, *args, **kwargs):
            result = stub(cmd, *args, **kwargs)
            cmd = [str(part) for part in cmd]
            if cmd[1:4] == ["-m", "mlmm", "dft"]:
                path = Path(option(cmd[4:], "--out-dir")) / "result.yaml"
                frame = read_frame(Path(option(cmd[4:], "-i")))
                data = yaml.safe_load(path.read_text())
                # Distinct MM term per frame so ML-region DFT and ML(DFT)/MM barriers differ by > 3 kcal/mol.
                data["mlmm_energy"]["E_total_ml_dft_mm_hartree"] = dft_energy(frame) - 0.5 - 0.008 * frame
                path.write_text(yaml.safe_dump(data, sort_keys=False))
            return result

        monkeypatch.setattr(subprocess, "run", add_mm_term)

    run = run_all(
        tmp_path, monkeypatch, frames=frames, extra=("--tsopt", "--dft"),
        wrap=wrap,
    )
    assert run.result.exit_code == 0, run.result.output[-3000:]
    summary = run.summary
    (segment,) = summary["post_segments"]

    # Diagram belongs to dft_mlmm, NOT raw ML-region dft.
    assert segment["dft"]["diagram"] is None
    assert segment["dft_mlmm"]["diagram"] is not None
    assert segment["dft_mlmm"]["diagram"].endswith("energy_diagram_DFT.png")

    dft_diag = next(d for d in summary["energy_diagrams"] if d["name"] == "energy_diagram_DFT_all")
    assert "// ML/MM" in dft_diag["title"]
    assert dft_diag["energies_au"] == pytest.approx(segment["dft_mlmm"]["energies_au"], rel=1e-9)
    assert dft_diag["energies_kcal"] == pytest.approx(segment["dft_mlmm"]["energies_kcal"], abs=1e-6)
    # Confirm it differs significantly from raw ML-region DFT.
    assert abs(dft_diag["energies_kcal"][1] - segment["dft"]["barrier_kcal"]) > 1.0
