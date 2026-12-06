"""MM calculators of the same topology share one loaded hessian_ff system (D917).

For a large topology one load holds about 11 GB and briefly needs about 23 GB more,
and every MLMMCore builds its own MM calculators from its own ParmEd-written copy of
the topology, so a topology is loaded once.
"""

from pathlib import Path

import numpy as np
import pytest
import torch

hessian_ff = pytest.importorskip("hessian_ff")
from hessian_ff import ForceFieldTorch, load_coords, load_system  # noqa: E402

from mlmm.backends import mlmm_calc  # noqa: E402
from mlmm.backends.mlmm_calc import KCALMOL2EV, hessianffCalculator  # noqa: E402

DATA = Path(hessian_ff.__file__).resolve().parent / "tests" / "data" / "small"
PARM7 = DATA / "complex.parm7"
RST7 = DATA / "complex.rst7"
OTHER_PARM7 = Path(__file__).resolve().parent / "smoke" / "r_complex.parm7"


@pytest.fixture
def loads(monkeypatch):
    """Empty the cache and record every load_system call made by the calculators."""
    monkeypatch.setattr(mlmm_calc, "_HESSIAN_FF_CACHE", mlmm_calc.OrderedDict())
    calls = []
    real = mlmm_calc.load_system

    def counting(path, *args, **kwargs):
        calls.append(str(path))
        return real(path, *args, **kwargs)

    monkeypatch.setattr(mlmm_calc, "load_system", counting)
    return calls


def _rewrite(src: Path, dst: Path, *, stamp: str, title: str | None = None) -> Path:
    """Copy ``src`` as ParmEd writes it: a new write time on the %VERSION line."""
    lines = src.read_text().splitlines(keepends=True)
    assert lines[0].startswith("%VERSION")
    lines[0] = f"%VERSION  VERSION_STAMP = V0001.000  DATE = {stamp}".ljust(80) + "\n"
    if title is not None:
        assert lines[1].startswith("%FLAG TITLE")
        lines[3] = title.ljust(80) + "\n"
    dst.write_text("".join(lines))
    return dst


def test_rewritten_copies_are_loaded_once_and_give_unchanged_results(tmp_path, loads):
    p1 = _rewrite(PARM7, tmp_path / "a.parm7", stamp="12/06/26  18:56:38")
    p2 = _rewrite(PARM7, tmp_path / "b.parm7", stamp="12/06/26  18:56:39")
    assert p1.read_bytes() != p2.read_bytes()
    c1 = hessianffCalculator(str(p1), threads=0)
    c2 = hessianffCalculator(str(p2), threads=0)
    assert len(loads) == 1
    assert c1.system is c2.system and c1.ff is c2.ff

    system = load_system(str(PARM7), device="cpu").to(dtype=torch.float64)
    xyz = load_coords(str(RST7), natom=system.natom, dtype=torch.float64)
    out, force = ForceFieldTorch(system).energy_force(xyz, force_calc_mode="Analytical")
    ref_e = float(out["E_total"]) * KCALMOL2EV
    ref_f = force.numpy() * KCALMOL2EV

    pos = xyz.numpy().copy()
    moved = pos.copy()
    moved[0] += 0.05
    e1, f1 = c1._energy_forces_from_positions(pos)
    e2, _ = c2._energy_forces_from_positions(moved)
    e1_again, f1_again = c1._energy_forces_from_positions(pos)
    assert e2 != pytest.approx(e1)
    for e, f in ((e1, f1), (e1_again, f1_again)):
        assert e == pytest.approx(ref_e, rel=1e-12, abs=1e-12)
        np.testing.assert_allclose(f, ref_f, rtol=1e-12, atol=1e-12)


def test_other_topologies_are_loaded_separately_and_the_cache_is_bounded(tmp_path, loads):
    paths = [
        PARM7,
        OTHER_PARM7,
        _rewrite(PARM7, tmp_path / "titled.parm7", stamp="12/06/26  00:00:00", title="other_title"),
    ]
    calcs = [hessianffCalculator(str(p), threads=0) for p in paths]
    assert len(loads) == 3
    assert len({id(c.system) for c in calcs}) == 3
    assert len(mlmm_calc._HESSIAN_FF_CACHE) == mlmm_calc._HESSIAN_FF_CACHE_SIZE == 2

    hessianffCalculator(str(paths[0]), threads=0)  # evicted, so loaded again
    assert len(loads) == 4
    hessianffCalculator(str(paths[2]), threads=0)  # still held
    assert len(loads) == 4
