"""MM terms among frozen atoms are added as a cached constant (hessian_ff.frozen_split).

The real-system MM calculator of an ML/MM model skips the terms whose atoms are
all frozen and adds their energy and forces from a cache keyed by the frozen
coordinates. The energy and the full force vector (frozen atoms included) must
equal the full evaluation within rounding, and a calculator without frozen
atoms must keep the full evaluation unchanged.
"""

from pathlib import Path

import numpy as np
import pytest
import torch

hessian_ff = pytest.importorskip("hessian_ff")
from hessian_ff import load_coords  # noqa: E402
from hessian_ff.frozen_split import FrozenSplit  # noqa: E402

from mlmm.backends import mlmm_calc  # noqa: E402
from mlmm.backends.mlmm_calc import KCALMOL2EV, hessianffCalculator  # noqa: E402

DATA = Path(hessian_ff.__file__).resolve().parent / "tests" / "data" / "small"
PARM7 = DATA / "complex.parm7"
RST7 = DATA / "complex.rst7"

E_TOL = 1e-8  # kcal/mol
F_TOL = 1e-8  # kcal/mol/Angstrom


@pytest.fixture(autouse=True)
def fresh_caches(monkeypatch):
    monkeypatch.setattr(mlmm_calc, "_HESSIAN_FF_CACHE", mlmm_calc.OrderedDict())
    monkeypatch.setattr(mlmm_calc, "_FROZEN_SPLIT_CACHE", mlmm_calc.OrderedDict())


def _coords(calc) -> np.ndarray:
    xyz = load_coords(str(RST7), natom=calc.natom, device="cpu", dtype=torch.float64)
    return xyz.numpy().copy()


def _frozen(natom: int, seed: int = 0, frac: float = 0.7) -> list[int]:
    rng = np.random.default_rng(seed)
    return sorted(int(i) for i in rng.choice(natom, size=int(frac * natom), replace=False))


def _full(calc_full, x):
    e, f = calc_full._energy_forces_from_positions(x)
    return e / KCALMOL2EV, f / KCALMOL2EV


def _split(calc, x):
    e, f = calc._energy_forces_from_positions(x)
    return e / KCALMOL2EV, f / KCALMOL2EV


def _assert_same(a, b):
    assert abs(a[0] - b[0]) <= E_TOL, (a[0], b[0])
    assert np.max(np.abs(a[1] - b[1])) <= F_TOL


def test_split_counts_add_up_to_full_counts():
    calc = hessianffCalculator(str(PARM7), threads=0)
    s = calc.system
    frozen = _frozen(calc.natom)
    fz = np.zeros(calc.natom, dtype=bool)
    fz[frozen] = True
    split = FrozenSplit(s, frozen)

    def frozen_only(*cols):
        m = np.ones(cols[0].numel(), dtype=bool)
        for c in cols:
            m &= fz[c.numpy()]
        return int(m.sum())

    expect = {
        "bond": frozen_only(s.bond_i, s.bond_j),
        "angle": frozen_only(s.angle_i, s.angle_j, s.angle_k),
        "dihedral": frozen_only(s.dihed_i, s.dihed_j, s.dihed_k, s.dihed_l),
        "cmap": frozen_only(s.cmap_i, s.cmap_j, s.cmap_k, s.cmap_l, s.cmap_m),
        "pair14": frozen_only(s.pair14_i, s.pair14_j),
        "pair": frozen_only(s.pair_i, s.pair_j),
    }
    for kind, (n_full, n_active) in split.counts.items():
        assert n_active + expect[kind] == n_full, kind
    assert split.counts["pair"][0] == int(s.pair_i.numel())
    # The random frozen set leaves frozen-only terms of every common kind.
    for kind in ("bond", "angle", "dihedral", "pair14", "pair"):
        assert expect[kind] > 0, kind
    # Active pairs keep their original order.
    keep = ~(fz[s.pair_i.numpy()] & fz[s.pair_j.numpy()])
    assert np.array_equal(split.sub.pair_i.numpy(), s.pair_i.numpy()[keep])
    assert np.array_equal(split.sub.pair_j.numpy(), s.pair_j.numpy()[keep])


def test_energy_and_all_forces_match_full_evaluation():
    calc_full = hessianffCalculator(str(PARM7), threads=0)
    frozen = _frozen(calc_full.natom)
    calc = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    assert calc._frozen_split is not None
    assert calc_full._frozen_split is None

    x0 = _coords(calc)
    movable = np.setdiff1d(np.arange(calc.natom), frozen)
    rng = np.random.default_rng(1)

    # First call with these frozen coordinates: the full evaluation itself.
    first = _split(calc, x0)
    ref0 = _full(calc_full, x0)
    assert first[0] == ref0[0]
    assert np.array_equal(first[1], ref0[1])

    for _ in range(5):
        x = x0.copy()
        x[movable] += rng.normal(scale=0.05, size=(movable.size, 3))
        _assert_same(_split(calc, x), _full(calc_full, x))

    entry = calc._frozen_split._entries[-1]
    assert entry.e_frozen is not None and entry.x0 is None
    # Frozen-only terms exert no force on movable atoms.
    assert torch.count_nonzero(entry.f_frozen[calc._frozen_split.movable_idx]) == 0


def test_changed_frozen_coordinates_refresh_the_constant():
    calc_full = hessianffCalculator(str(PARM7), threads=0)
    frozen = _frozen(calc_full.natom, seed=2)
    calc = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    x0 = _coords(calc)
    movable = np.setdiff1d(np.arange(calc.natom), frozen)
    rng = np.random.default_rng(3)

    for x in (x0, x0 + 0.0):
        _split(calc, x)
    x1 = x0.copy()
    x1[frozen] += rng.normal(scale=0.05, size=(len(frozen), 3))
    # A new frozen geometry is a miss: the full evaluation, bit for bit.
    miss = _split(calc, x1)
    ref = _full(calc_full, x1)
    assert miss[0] == ref[0] and np.array_equal(miss[1], ref[1])
    for _ in range(3):
        x = x1.copy()
        x[movable] += rng.normal(scale=0.05, size=(movable.size, 3))
        _assert_same(_split(calc, x), _full(calc_full, x))
    # Returning to the first frozen geometry reuses its constant and stays exact.
    x = x0.copy()
    x[movable] += rng.normal(scale=0.05, size=(movable.size, 3))
    _assert_same(_split(calc, x), _full(calc_full, x))


def test_energy_only_calls_match():
    calc_full = hessianffCalculator(str(PARM7), threads=0)
    frozen = _frozen(calc_full.natom, seed=4)
    calc = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    x0 = _coords(calc)
    movable = np.setdiff1d(np.arange(calc.natom), frozen)
    rng = np.random.default_rng(5)
    for _ in range(3):
        x = x0.copy()
        x[movable] += rng.normal(scale=0.05, size=(movable.size, 3))
        e = calc._energy_from_positions(x) / KCALMOL2EV
        e_ref = calc_full._energy_from_positions(x) / KCALMOL2EV
        assert abs(e - e_ref) <= E_TOL


@pytest.mark.parametrize("frozen", [None, [], "all"])
def test_no_or_all_frozen_atoms_keep_the_full_evaluation(frozen):
    calc_ref = hessianffCalculator(str(PARM7), threads=0)
    if frozen == "all":
        frozen = list(range(calc_ref.natom))
    calc = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    assert calc._frozen_split is None
    x = _coords(calc)
    out, force = calc.ff.energy_force(
        torch.as_tensor(x, dtype=torch.float64), force_calc_mode="Analytical"
    )
    e, f = calc._energy_forces_from_positions(x)
    assert e == float(out["E_total"]) * KCALMOL2EV
    assert np.array_equal(f, force.numpy() * KCALMOL2EV)


def test_calculators_share_one_split_per_frozen_set():
    natom = hessianffCalculator(str(PARM7), threads=0).natom
    frozen = _frozen(natom, seed=6)
    c1 = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    c2 = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=list(reversed(frozen)))
    c3 = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen[:-1])
    assert c1._frozen_split is c2._frozen_split
    assert c3._frozen_split is not c1._frozen_split


_ZERO_CALC = '''
import numpy as np
from ase.calculators.calculator import Calculator, all_changes


class Zero(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}


def get_calculator(**kwargs):
    return Zero()
'''


def _three_layer_inputs(tmp_path):
    """The small complex with its far MM half in the frozen layer (B = 20)."""
    lines = (DATA / "p_complex_layered.pdb").read_text().splitlines(keepends=True)
    rows = [i for i, line in enumerate(lines) if line.startswith(("ATOM", "HETATM"))]
    xyz = np.array([[float(lines[i][c:c + 8]) for c in (30, 38, 46)] for i in rows])
    bfac = np.array([float(lines[i][60:66]) for i in rows])
    ml = np.nonzero(bfac < 5.0)[0]
    mm = np.nonzero(bfac >= 5.0)[0]
    dist = np.min(np.linalg.norm(xyz[mm][:, None] - xyz[ml][None], axis=2), axis=1)
    for k in mm[dist > np.median(dist)]:
        i = rows[k]
        lines[i] = lines[i][:60] + f"{20.0:6.2f}" + lines[i][66:]
    pdb = tmp_path / "layered.pdb"
    pdb.write_text("".join(lines))
    model = tmp_path / "model.pdb"
    model.write_text("".join(lines[rows[k]] for k in ml) + "END\n")
    calc_file = tmp_path / "zero_calc.py"
    calc_file.write_text(_ZERO_CALC)
    return pdb, model, calc_file, xyz


@pytest.mark.timeout(600)
def test_microiteration_macro_and_micro_calls_reuse_the_frozen_part(tmp_path):
    """The macro calculator of a microiteration freezes the movable MM atoms that
    the micro steps move. Its MM split must use the frozen layer, as the base
    calculator does, or every macro call after a micro step is a full evaluation."""
    from pysisyphus.constants import ANG2BOHR

    from mlmm.backends.mlmm_calc import mlmm, mlmm_mm_only
    from mlmm.workflows._microiteration import resolve_partition_from_core

    pdb, model, calc_file, xyz = _three_layer_inputs(tmp_path)
    cfg = dict(
        input_pdb=str(pdb), real_parm7=str(DATA / "p_complex.parm7"), model_pdb=str(model),
        model_charge=-1, model_mult=1, backend="custom", calc_file=str(calc_file),
        ml_device="cpu", mm_threads=1, compile_model=False,
    )
    base = mlmm(**cfg)
    core = base.core
    assert core.frozen_layer_indices
    n = len(xyz)
    part = resolve_partition_from_core(core, n, core.freeze_atoms)
    assert set(part.macro_freeze_atoms) > set(core.frozen_layer_indices)
    macro = mlmm(
        **dict(cfg, freeze_atoms=list(part.macro_freeze_atoms)),
        _high_level_backend=core._ml_backend,
    )
    micro = mlmm_mm_only(core, freeze_atoms=list(part.micro_freeze_atoms))

    split = core.calc_real_low._frozen_split
    assert split is not None
    assert macro.core.calc_real_low._frozen_split is split
    assert split.frozen_idx.tolist() == sorted(core.frozen_layer_indices)

    x = xyz * ANG2BOHR
    rng = np.random.default_rng(0)
    macro_atoms = np.asarray(part.macro_active_atoms)
    micro_atoms = np.asarray(part.micro_active_atoms)
    full = hessianffCalculator(str(DATA / "p_complex.parm7"), threads=0)
    for _ in range(4):
        macro.get_forces(["X"] * n, x.reshape(-1))
        x[macro_atoms] += rng.normal(scale=0.002, size=(macro_atoms.size, 3))
        micro.get_forces(["X"] * n, x.reshape(-1))
        x[micro_atoms] += rng.normal(scale=0.002, size=(micro_atoms.size, 3))
    assert split.stats["calls"] == 8
    assert split.stats["miss"] == 1
    # The reused frozen part still gives the full MM result.
    pos = x / ANG2BOHR
    _assert_same(_split(core.calc_real_low, pos), _full(full, pos))


def test_debug_variable_reports_misses_with_the_frozen_change(monkeypatch, capsys):
    monkeypatch.setenv("MLMM_DEBUG_FROZEN_SPLIT", "1")
    calc_full = hessianffCalculator(str(PARM7), threads=0)
    frozen = _frozen(calc_full.natom, seed=7)
    calc = hessianffCalculator(str(PARM7), threads=0, frozen_atoms=frozen)
    x0 = _coords(calc)
    _split(calc, x0)
    x1 = x0.copy()
    x1[frozen[0]] += 1.0e-3
    _split(calc, x1)
    err = capsys.readouterr().err
    assert "[frozen-split] new split" in err
    assert "miss 1 of 1 calls: entries=0 nearest max|dx|=none" in err
    assert "miss 2 of 2 calls: entries=1 nearest max|dx|=1.000e-03 A on 1 atoms" in err
    assert calc._frozen_split.stats == {"calls": 2, "miss": 2, "resolve": 0, "hit": 0, "repeat": 0}
