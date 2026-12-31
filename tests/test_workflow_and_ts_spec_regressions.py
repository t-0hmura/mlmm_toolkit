"""Regression tests for TS mode matching vectorization and workflow specification updates in mlmm-toolkit."""

from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import click
import numpy as np
import pytest
from click.testing import CliRunner

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="mlmm requires Python >= 3.12",
)


# ---------------------------------------------------------------------------
# TS exact physical mode matching vectorization
# ---------------------------------------------------------------------------
def test_match_exact_physical_mode_batch_matches_legacy_scalar_loop():
    from functools import partial
    import torch
    from ase.data import atomic_masses
    from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer

    rng = np.random.default_rng(20261231)
    n_atoms = 80
    n_dof = 3 * n_atoms
    raw = rng.normal(size=(n_dof, n_dof))
    modes_np, _ = np.linalg.qr(raw)
    modes = torch.as_tensor(modes_np, dtype=torch.float64)
    freqs = np.concatenate(([-320.0, -45.0], np.linspace(15.0, 3200.0, n_dof - 2)))
    neg_mask = freqs < -5.0
    atomic_numbers = rng.choice(np.array([1, 6, 7, 8], dtype=int), size=n_atoms)
    masses = np.array([atomic_masses[int(z)] for z in atomic_numbers], dtype=float)
    mass_sqrt = np.sqrt(np.repeat(masses, 3))

    def make_opt(coord_type: str, ref_mode, ts_mode, internal=None):
        opt = RSIRFOptimizer.__new__(RSIRFOptimizer)
        opt._using_active_dofs = False
        opt._active_dof_indices = None
        opt.saddle_imaginary_threshold_cm = 5.0
        opt.roots = [0]
        opt.ts_modes = [ts_mode]
        opt.cur_H = None
        opt._last_exact_physical_mode = None
        opt.geometry = SimpleNamespace(
            coord_type=coord_type,
            atomic_numbers=atomic_numbers,
            masses_rep=np.repeat(masses, 3),
            coords=np.zeros(ts_mode.size),
            cart_coords=np.zeros(n_dof),
            freeze_atoms=[],
            internal=internal,
        )
        opt.reference_mode = ref_mode
        return opt

    projection_info = {"active_atoms": list(range(n_atoms))}
    cur_mode = rng.normal(size=n_dof)
    cur_mode /= np.linalg.norm(cur_mode)

    opt_cart = make_opt("cart", None, cur_mode)
    mfm_cart = partial(
        opt_cart._recovery_mode_from_mw,
        projection_info=projection_info,
        internal_jacobian=None,
        hessian_size=n_dof,
    )
    opt_cart._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_cart,
        allow_batch=True, batch_projection_info=projection_info, batch_hessian_size=n_dof,
    )
    rb = (
        opt_cart._last_exact_target_mode_index,
        opt_cart._last_exact_target_mode_overlap,
        opt_cart._last_exact_target_mode_is_negative,
    )
    opt_cart._match_exact_physical_mode(freqs, modes, neg_mask, n_dof, mfm_cart, allow_batch=False)
    rl = (
        opt_cart._last_exact_target_mode_index,
        opt_cart._last_exact_target_mode_overlap,
        opt_cart._last_exact_target_mode_is_negative,
    )
    assert (rb[0], rb[2]) == (rl[0], rl[2])
    assert abs(rb[1] - rl[1]) < 1e-13

    ref_mode = modes_np[0] / mass_sqrt
    ref_mode /= np.linalg.norm(ref_mode)
    opt_ref = make_opt("cart", ref_mode, cur_mode)
    mfm_ref = partial(
        opt_ref._recovery_mode_from_mw,
        projection_info=projection_info,
        internal_jacobian=None,
        hessian_size=n_dof,
    )
    opt_ref._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm_ref,
        allow_batch=True, batch_projection_info=projection_info, batch_hessian_size=n_dof,
    )
    rrb = (
        opt_ref._last_exact_target_mode_index,
        opt_ref._last_exact_target_mode_overlap,
        opt_ref._last_exact_target_mode_is_negative,
    )
    opt_ref._match_exact_physical_mode(freqs, modes, neg_mask, n_dof, mfm_ref, allow_batch=False)
    rrl = (
        opt_ref._last_exact_target_mode_index,
        opt_ref._last_exact_target_mode_overlap,
        opt_ref._last_exact_target_mode_is_negative,
    )
    assert (rrb[0], rrb[2]) == (rrl[0], rrl[2]) == (0, True)
    assert abs(rrb[1] - rrl[1]) < 1e-13


def test_match_exact_physical_mode_batch_is_fast_at_large_dof():
    from functools import partial
    import torch
    from pysisyphus.tsoptimizers.RSIRFOptimizer import RSIRFOptimizer

    rng = np.random.default_rng(7)
    n_atoms = 300
    n_dof = 3 * n_atoms
    modes_np = rng.normal(size=(n_dof, n_dof))
    modes_np /= np.linalg.norm(modes_np, axis=1, keepdims=True)
    modes = torch.as_tensor(modes_np, dtype=torch.float64)
    freqs = np.concatenate(([-250.0], np.linspace(10.0, 3000.0, n_dof - 1)))
    neg_mask = freqs < -5.0
    cur_mode = modes_np[0].copy()
    opt = RSIRFOptimizer.__new__(RSIRFOptimizer)
    opt._using_active_dofs = False
    opt._active_dof_indices = None
    opt.saddle_imaginary_threshold_cm = 5.0
    opt.roots = [0]
    opt.ts_modes = [cur_mode]
    opt.cur_H = None
    opt._last_exact_physical_mode = None
    opt.geometry = SimpleNamespace(
        coord_type="cart",
        atomic_numbers=np.full(n_atoms, 6, dtype=int),
        masses_rep=np.full(n_dof, 12.011, dtype=float),
        coords=np.zeros(n_dof),
        cart_coords=np.zeros(n_dof),
        freeze_atoms=[],
        internal=None,
    )
    opt.reference_mode = None
    proj = {"active_atoms": list(range(n_atoms))}
    mfm = partial(opt._recovery_mode_from_mw, projection_info=proj, internal_jacobian=None, hessian_size=n_dof)

    t0 = time.perf_counter()
    opt._match_exact_physical_mode(
        freqs, modes, neg_mask, n_dof, mfm,
        allow_batch=True, batch_projection_info=proj, batch_hessian_size=n_dof,
    )
    assert opt._last_exact_target_mode_index == 0
    assert opt._last_exact_target_mode_is_negative is True
    assert opt._last_exact_target_mode_overlap > 0.999999
    assert (time.perf_counter() - t0) < 1.0


# ---------------------------------------------------------------------------
# OpenMM CPU finite-difference Hessian warning + --openmm-cpu-fp64 flag
# ---------------------------------------------------------------------------
def test_openmm_cpu_fp64_option_exposed_and_forwarded():
    from mlmm.cli import cli as root_cli
    from mlmm.core.defaults import MLMM_CALC_KW
    from mlmm.workflows._all_helpers import append_backend_forwarding_args

    assert MLMM_CALC_KW["openmm_cpu_fp64"] is False
    ctx = click.Context(root_cli)
    for cmd_name in (
        "opt", "tsopt", "irc", "freq", "scan", "scan2d", "scan3d",
        "path-opt", "path-search", "sp", "dft", "all",
    ):
        cmd = root_cli.get_command(ctx, cmd_name)
        flags = {
            opt
            for param in cmd.params
            for opt in list(param.opts) + list(param.secondary_opts)
        }
        assert "--openmm-cpu-fp64" in flags, cmd_name
        assert "--no-openmm-cpu-fp64" in flags, cmd_name

    args: list[str] = []
    append_backend_forwarding_args(
        args,
        backend="uma",
        embedcharge=False,
        embedcharge_cutoff=None,
        embedcharge_explicit=False,
        link_atom_method=None,
        mm_backend="openmm",
        use_cmap=True,
        openmm_cpu_fp64=True,
    )
    assert "--openmm-cpu-fp64" in args


def test_openmm_cpu_fd_hessian_warns_unless_fp64_enabled(monkeypatch):
    from ase import Atoms
    from mlmm.backends.mlmm_calc import OpenMMCalculator
    import mlmm.io.hessian_calc as hc_mod

    monkeypatch.setattr(
        hc_mod,
        "hessian_calc",
        lambda atoms, calc, **kw: np.zeros((3 * len(atoms), 3 * len(atoms))),
    )

    class _FakeOpenMM(OpenMMCalculator):
        def __init__(self, cpu_fp64: bool):
            self.device = "cpu"
            self.cpu_fp64 = cpu_fp64
            self._vsite_idx = []

    atoms = Atoms("H", positions=[[0.0, 0.0, 0.0]])
    calc_sp = _FakeOpenMM(cpu_fp64=False)
    with pytest.warns(UserWarning, match="single precision"):
        H, _ = calc_sp.finite_difference_hessian(atoms, delta=1e-3)
    assert H.shape == (3, 3)

    calc_fp64 = _FakeOpenMM(cpu_fp64=True)
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        calc_fp64.finite_difference_hessian(atoms, delta=1e-3)
    assert not [w for w in caught if "single precision" in str(w.message)]


# ---------------------------------------------------------------------------
# Non-contiguous ML region 1-3 / 1-4 exclusion loss warning
# ---------------------------------------------------------------------------
def test_noncontiguous_ml_selection_warns_on_1_3_and_1_4_loss():
    from mlmm.backends.mlmm_calc import _warn_noncontiguous_ml_exclusions

    class _Atom:
        def __init__(self, idx: int):
            self.idx = idx

    class _Bond:
        def __init__(self, a1, a2):
            self.atom1 = a1
            self.atom2 = a2

    atoms = [_Atom(i) for i in range(6)]
    # Chain 0-1-2-3 plus separate non-bonded dimer 4-5
    bonds = [_Bond(atoms[0], atoms[1]), _Bond(atoms[1], atoms[2]), _Bond(atoms[2], atoms[3]), _Bond(atoms[4], atoms[5])]
    top = SimpleNamespace(atoms=atoms, bonds=bonds)

    # Skipping atom 1 drops 1-3 exclusion between 0 and 2.
    with pytest.warns(UserWarning, match="1-3"):
        _warn_noncontiguous_ml_exclusions(top, [0, 2])

    # Skipping atoms 1 and 2 drops 1-4 scaling between 0 and 3.
    with pytest.warns(UserWarning, match="1-4"):
        _warn_noncontiguous_ml_exclusions(top, [0, 3])

    # Contiguous selection + separate non-bonded substrate does NOT warn.
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _warn_noncontiguous_ml_exclusions(top, [0, 1, 2, 4, 5])
    assert not [w for w in caught if "Non-contiguous ML" in str(w.message)]


# ---------------------------------------------------------------------------
# Reject integer atom indices on PDBs with removed altloc records
# ---------------------------------------------------------------------------
_ALTLOC_PDB = """\
ATOM      1  CA AALA A   1       0.000   0.000   0.000  0.70 10.00           C
ATOM      2  CA BALA A   1       0.100   0.000   0.000  0.30 10.00           C
ATOM      3  CB  ALA A   1       1.500   0.000   0.000  1.00 10.00           C
END
"""


def test_altloc_pdb_rejects_integer_indices(tmp_path):
    from mlmm.core.utils import (
        load_pdb_atom_metadata,
        parse_scan_list_quads,
        prepare_input_structure,
        reject_altloc_integer_indices,
    )

    alt_pdb = tmp_path / "alt.pdb"
    alt_pdb.write_text(_ALTLOC_PDB, encoding="utf-8")
    prep = prepare_input_structure(alt_pdb)
    try:
        assert prep.has_altloc_removed
        with pytest.raises(click.BadParameter, match="fix-altloc"):
            reject_altloc_integer_indices(prep, [0], option_name="--freeze-atoms")
        atom_meta = load_pdb_atom_metadata(prep.geom_path)
        with pytest.raises(click.BadParameter, match="fix-altloc"):
            parse_scan_list_quads(
                "[(1, 2, 1.0, 2.0)]",
                expected_len=1,
                one_based=True,
                atom_meta=atom_meta,
                option_name="-s",
                forbid_int_indices=prep.has_altloc_removed,
                altloc_source=str(alt_pdb),
            )
    finally:
        prep.cleanup()


# ---------------------------------------------------------------------------
# extract warns on missing-loop termini
# ---------------------------------------------------------------------------
_MISSING_LOOP_PDB = """\
ATOM      1  N   ALA A  10       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A  10       1.450   0.000   0.000  1.00 10.00           C
ATOM      3  C   ALA A  10       2.000   1.400   0.000  1.00 10.00           C
ATOM      4  O   ALA A  10       1.300   2.400   0.000  1.00 10.00           O
ATOM      5  H   ALA A  10      -0.500   0.850   0.000  1.00 10.00           H
ATOM      6  N   GLY A  15      12.000   0.000   0.000  1.00 10.00           N
ATOM      7  CA  GLY A  15      13.450   0.000   0.000  1.00 10.00           C
ATOM      8  C   GLY A  15      14.000   1.400   0.000  1.00 10.00           C
ATOM      9  O   GLY A  15      13.300   2.400   0.000  1.00 10.00           O
ATOM     10  OXT GLY A  15      15.250   1.500   0.000  1.00 10.00           O
ATOM     11  H   GLY A  15      11.500   0.850   0.000  1.00 10.00           H
END
"""

_CONTIGUOUS_PEPTIDE_PDB = """\
ATOM      1  N   ALA A  10       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  ALA A  10       1.450   0.000   0.000  1.00 10.00           C
ATOM      3  C   ALA A  10       2.000   1.400   0.000  1.00 10.00           C
ATOM      4  O   ALA A  10       1.300   2.400   0.000  1.00 10.00           O
ATOM      5  H   ALA A  10      -0.500   0.850   0.000  1.00 10.00           H
ATOM      6  N   GLY A  11       3.330   1.400   0.000  1.00 10.00           N
ATOM      7  CA  GLY A  11       4.050   2.660   0.000  1.00 10.00           C
ATOM      8  C   GLY A  11       5.550   2.660   0.000  1.00 10.00           C
ATOM      9  O   GLY A  11       6.150   3.730   0.000  1.00 10.00           O
ATOM     10  OXT GLY A  11       6.200   1.600   0.000  1.00 10.00           O
ATOM     11  H   GLY A  11       3.800   0.520   0.000  1.00 10.00           H
END
"""


def test_extract_warns_on_missing_loop_termini(tmp_path, capsys):
    from Bio.PDB import PDBParser
    from mlmm.workflows.extract import (
        _detect_missing_loop_termini,
        _warn_missing_loop_termini,
    )

    parser = PDBParser(QUIET=True)
    gap_pdb = tmp_path / "missing_loop.pdb"
    gap_pdb.write_text(_MISSING_LOOP_PDB, encoding="utf-8")
    struct = parser.get_structure("gap", str(gap_pdb))
    selected = {res.get_full_id() for m in struct for c in m for res in c}

    findings = _detect_missing_loop_termini(struct, selected, {})
    assert len(findings) == 2
    assert {side for _, side, _ in findings} == {"C", "N"}
    _warn_missing_loop_termini(struct, selected, {})
    assert "missing-loop" in capsys.readouterr().err.lower()

    contig_pdb = tmp_path / "contiguous.pdb"
    contig_pdb.write_text(_CONTIGUOUS_PEPTIDE_PDB, encoding="utf-8")
    struct_ok = parser.get_structure("ok", str(contig_pdb))
    selected_ok = {res.get_full_id() for m in struct_ok for c in m for res in c}
    assert _detect_missing_loop_termini(struct_ok, selected_ok, {}) == []


# ---------------------------------------------------------------------------
# Nonlinear symmetry number tolerance (0.01 A) and C1 vs fallback
# ---------------------------------------------------------------------------
def test_symmetry_number_pdb_rounding_and_c1_vs_fallback():
    from thermoanalysis.QCData import detect_point_group_and_symmetry_number

    h2o = np.array([[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])
    theta = 0.73
    rot = np.array(
        [
            [math.cos(theta), -math.sin(theta), 0.0],
            [math.sin(theta), math.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    assert detect_point_group_and_symmetry_number([8, 1, 1], np.round(h2o @ rot.T, 3)) == (
        "C2v",
        2,
        "auto",
    )
    chfclbr = [
        [0.0, 0.0, 0.0],
        [1.09, 0.0, 0.0],
        [-0.45, 1.28, 0.0],
        [-0.59, -0.83, 1.44],
        [-0.64, -0.90, -1.56],
    ]
    assert detect_point_group_and_symmetry_number([6, 1, 9, 17, 35], chfclbr) == (
        "C1",
        1,
        "auto",
    )


# ---------------------------------------------------------------------------
# IRC gradient convergence priority & spectator-invariant inflection
# ---------------------------------------------------------------------------
def test_irc_gradient_convergence_outranks_predictor_exhaustion(tmp_path):
    from pysisyphus.Geometry import Geometry
    from pysisyphus.irc.IRC import IRC

    class _FlatStepIRC(IRC):
        def prepare(self, direction):
            super().prepare(direction)
            self.past_inflection = True

        def step(self):
            self.integration_stop_requested = True
            self.integration_stop_reason = (
                "Predictor integration exhausted before reaching its requested step length."
            )

    class _ShallowCalc:
        def get_forces(self, atoms, coords):
            return {"energy": 0.0, "forces": np.array([-1.0e-5, 0.0, 0.0])}

        get_energy = get_forces

    g = Geometry(("H",), np.zeros(3), coord_type="cart")
    g.set_calculator(_ShallowCalc())
    irc = _FlatStepIRC(g, out_dir=tmp_path / "ok", downhill=True)
    irc.init_hessian = np.eye(3)
    irc.irc("downhill")
    assert irc.converged is True


def test_irc_past_inflection_not_diluted_by_spectator_atoms():
    from pysisyphus.irc.IRC import IRC

    irc = IRC.__new__(IRC)
    irc.rms_grad_thresh = 1.0e-3
    irc._act_dofs = np.arange(3609)
    grad = np.zeros(3609, dtype=float)
    grad[0] = 0.045
    irc.geometry = SimpleNamespace(gradient=grad)
    rms = irc.active_rms_gradient()
    assert rms < irc.rms_grad_thresh
    assert irc._past_inflection_reached(rms) is True


# ---------------------------------------------------------------------------
# Dihedral unwrap & unbiased XYZ helper
# ---------------------------------------------------------------------------
def test_dihedral_unwrap_and_xyz_unbiased_helper():
    from mlmm.core.utils import xyz_string_with_energy
    from mlmm.domain.scan_coordinates import unwrap_dihedral_plot_values

    unwrapped = unwrap_dihedral_plot_values(
        [170.2, -179.9, -170.1], [170.0, 180.0, 190.0]
    )
    np.testing.assert_allclose(unwrapped, [170.2, 180.1, 189.9], atol=1e-9)

    class _BiasedGeom:
        def as_xyz(self):
            return "1\n-1.234567890000\nH 0.0 0.0 0.0\n"

    assert xyz_string_with_energy(_BiasedGeom(), energy=-2.5).splitlines()[1] == "-2.500000000000"
    assert xyz_string_with_energy(_BiasedGeom(), energy=float("nan")).splitlines()[1] == ""


def test_restrained_optimizer_xyz_outputs_write_unbiased_energy_only(tmp_path):
    import torch
    from pysisyphus.constants import ANG2BOHR
    from pysisyphus.Geometry import Geometry
    from pysisyphus.optimizers.LBFGS import LBFGS
    from pysisyphus.optimizers.RFOptimizer import RFOptimizer
    from mlmm.io.xyz_trajectory import parse_xyz_energy_comment
    from mlmm.workflows._hessian_device import HessianDeviceCalculator
    from mlmm.workflows.restraints import HarmonicBiasCalculator

    class _BaseDimer:
        def __init__(self, e0: float = -1.25, r_eq_ang: float = 1.0):
            self.e0 = e0
            self.r_eq = r_eq_ang * ANG2BOHR

        def get_forces(self, atoms, coords):
            c = np.asarray(coords, dtype=float).reshape(2, 3)
            diff = c[1] - c[0]
            r = float(np.linalg.norm(diff))
            k = 0.2
            e = self.e0 + 0.5 * k * (r - self.r_eq) ** 2
            u = diff / r
            f1 = -k * (r - self.r_eq) * u
            return {"energy": e, "forces": np.concatenate((-f1, f1))}

        get_energy = get_forces

        def get_hessian(self, atoms, coords):
            res = self.get_forces(atoms, coords)
            res["hessian"] = torch.eye(6, dtype=torch.float64) * 0.2
            return res

    base = _BaseDimer(e0=-1.25, r_eq_ang=1.0)
    biased = HarmonicBiasCalculator(base, k=50.0, pairs=[(0, 1, 2.0)])
    coords0 = np.array([0.0, 0.0, 0.0, 1.4 * ANG2BOHR, 0.0, 0.0])

    geom = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom.set_calculator(biased)
    opt = LBFGS(geom, out_dir=tmp_path / "lbfgs", dump=True, max_cycles=10)
    opt.run()

    final_unbiased = base.get_energy(geom.atoms, geom.cart_coords)["energy"]
    assert geom.energy > final_unbiased + 1e-3
    final_xyz = (tmp_path / "lbfgs" / "final_geometry.xyz").read_text(encoding="utf-8")
    assert parse_xyz_energy_comment(final_xyz.splitlines()[1])[0] == pytest.approx(final_unbiased, abs=1e-7)

    trj_lines = (tmp_path / "lbfgs" / "optimization_trj.xyz").read_text(encoding="utf-8").splitlines()
    assert len(trj_lines) >= 4 and len(trj_lines) % 4 == 0
    for start in range(0, len(trj_lines), 4):
        frame_e = parse_xyz_energy_comment(trj_lines[start + 1])[0]
        c0 = np.array([float(x) for x in trj_lines[start + 2].split()[1:4]]) * ANG2BOHR
        c1 = np.array([float(x) for x in trj_lines[start + 3].split()[1:4]]) * ANG2BOHR
        expected = base.get_energy(("H", "H"), np.concatenate((c0, c1)))["energy"]
        assert frame_e == pytest.approx(expected, abs=1e-7)

    assert parse_xyz_energy_comment(geom.copy_all().as_xyz().splitlines()[1])[0] == pytest.approx(final_unbiased, abs=1e-7)

    geom_rfo = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom_rfo.set_calculator(HessianDeviceCalculator(biased, torch.device("cpu")))
    rfo = RFOptimizer(geom_rfo, out_dir=tmp_path / "rfo", max_cycles=5)
    rfo.run()
    rfo_unbiased = base.get_energy(geom_rfo.atoms, geom_rfo.cart_coords)["energy"]
    rfo_xyz = (tmp_path / "rfo" / "final_geometry.xyz").read_text(encoding="utf-8")
    assert parse_xyz_energy_comment(rfo_xyz.splitlines()[1])[0] == pytest.approx(rfo_unbiased, abs=1e-7)

    zero_base = _BaseDimer(e0=0.0, r_eq_ang=1.4)
    zero_biased = HarmonicBiasCalculator(zero_base, k=50.0, pairs=[(0, 1, 2.0)])
    geom_z = Geometry(("H", "H"), coords0.copy(), coord_type="cart")
    geom_z.set_calculator(zero_biased)
    assert geom_z.energy > 1e-2
    assert parse_xyz_energy_comment(geom_z.as_xyz().splitlines()[1])[0] == pytest.approx(0.0, abs=1e-8)


# ---------------------------------------------------------------------------
# summary.json.bk backup + warning; trj2fig CSV 2-column 8-digit
# ---------------------------------------------------------------------------
def test_trj2fig_and_energy_diagram_backup_existing_summary_json(tmp_path):
    from mlmm.io import energy_diagram, trj2fig

    existing_payload = {"command": "all", "marker": "original-summary"}
    summary = tmp_path / "summary.json"
    summary.write_text(json.dumps(existing_payload), encoding="utf-8")

    trj = tmp_path / "traj.xyz"
    trj.write_text(
        "1\n-10.12345678\nH 0.0 0.0 0.0\n1\n-10.22345678\nH 0.0 0.0 1.0\n",
        encoding="utf-8",
    )
    runner = CliRunner()
    res = runner.invoke(
        trj2fig.cli,
        ["-i", str(trj), "-o", str(tmp_path / "e.csv"), "-r", "none", "--unit", "hartree", "--out-json"],
    )
    assert res.exit_code == 0, res.output
    assert "summary.json.bk" in res.output
    assert json.loads((tmp_path / "summary.json.bk").read_text()) == existing_payload
    assert json.loads(summary.read_text())["command"] == "trj2fig"

    with (tmp_path / "e.csv").open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ["frame", "energy_hartree"]
    assert rows[1] == ["0", "-10.12345678"]

    res2 = runner.invoke(
        energy_diagram.cli,
        ["-i", "[0.0, 10.0, -5.0]", "-o", str(tmp_path / "diag.png"), "--out-json"],
    )
    assert res2.exit_code == 0, res2.output
    assert "summary.json.bk" in res2.output
    assert json.loads(summary.read_text())["command"] == "energy-diagram"


# ---------------------------------------------------------------------------
# oniom-export warns on non-standard GLYCAM 1-4 scaling factors
# ---------------------------------------------------------------------------
def test_oniom_export_warns_on_nonstandard_1_4_scaling(capsys):
    from mlmm.workflows.oniom_export import _write_gaussian_ff_params

    a1 = SimpleNamespace(idx=0, type="Cg", atom_type="Cg", rmin=1.9, epsilon=0.1)
    a2 = SimpleNamespace(idx=1, type="Os", atom_type="Os", rmin=1.7, epsilon=0.1)
    a3 = SimpleNamespace(idx=2, type="Cg", atom_type="Cg", rmin=1.9, epsilon=0.1)
    a4 = SimpleNamespace(idx=3, type="Oh", atom_type="Oh", rmin=1.7, epsilon=0.1)
    glycam_dihed = SimpleNamespace(
        ignore_end=False,
        improper=False,
        type=SimpleNamespace(scee=1.0, scnb=1.0, phi_k=0.0, phase=0.0, per=1),
        atom1=a1,
        atom2=a2,
        atom3=a3,
        atom4=a4,
    )
    parm = SimpleNamespace(
        atoms=[a1, a2, a3, a4],
        bonds=[],
        angles=[],
        dihedrals=[glycam_dihed],
    )
    text = _write_gaussian_ff_params(parm, {})
    captured = capsys.readouterr()
    combined = captured.out + captured.err
    assert "NonBon 3 1 0 0 0.0 0.0 0.5 0.0 0.0 -1.2" in text
    assert "1-4 scaling" in combined or "SCEE" in combined


# ---------------------------------------------------------------------------
# UMA inference_settings / overrides YAML passthrough in mlmm
# ---------------------------------------------------------------------------
def test_mlmm_uma_yaml_passthrough():
    from mlmm.core.defaults import MLMM_CALC_KW

    assert "uma_inference_settings" in MLMM_CALC_KW
    assert "uma_overrides" in MLMM_CALC_KW

    pytest.importorskip("fairchem.core")
    from mlmm.backends import mlmm_calc
    assert mlmm_calc._load_fairchem() is True

    settings = mlmm_calc._uma_inference_settings(
        "fp32",
        analytical_hessian=False,
        parallel=False,
        uma_inference_settings={"max_atoms": 512, "predict_untrained_forces": ["omol"]},
    )
    assert settings.max_atoms == 512
    assert settings.predict_untrained_forces == {"omol"}

    with pytest.raises(ValueError, match="uma_inference_settings"):
        mlmm_calc._uma_inference_settings(
            "fp32",
            analytical_hessian=False,
            parallel=False,
            uma_inference_settings={"not_a_field": 1},
        )

    assert mlmm_calc._normalize_uma_predictor_overrides(None) is None
    assert mlmm_calc._normalize_uma_predictor_overrides({"a": 1}) == {"a": 1}
    with pytest.raises(ValueError, match="uma_overrides must be a mapping"):
        mlmm_calc._normalize_uma_predictor_overrides(["bad"])
