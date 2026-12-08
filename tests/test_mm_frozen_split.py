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
