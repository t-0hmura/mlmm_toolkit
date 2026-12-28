import numpy as np
import pytest

from pysisyphus.Geometry import Geometry
from mlmm.workflows import align_freeze


@pytest.mark.parametrize("offset, calls", [(0.0, 0), (0.0004, 0), (0.002, 0), (0.02, 1)])
def test_only_relaxes_when_aligned_anchors_need_to_move(tmp_path, monkeypatch, offset, calls):
    reference = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    mobile = reference.copy()
    mobile[1, 0] += offset
    mobile[3, 2] += 0.4
    atoms = ["C", "C", "C", "O"]
    divisor = align_freeze.BOHR2ANG
    g_ref = Geometry(atoms, (reference / divisor).ravel(), freeze_atoms=[0, 1, 2])
    g_mob = Geometry(atoms, (mobile / divisor).ravel(), freeze_atoms=[0, 1, 2])
    steps = []

    class Optimizer:
        is_converged = True

        def run(self):
            steps.append(True)

    monkeypatch.setattr(align_freeze, "_attach_calc_if_needed", lambda *args, **kwargs: None)
    monkeypatch.setattr(align_freeze, "_alignment_lbfgs", lambda *args: Optimizer())
    result = align_freeze.align_and_refine_pair_inplace(
        g_ref, g_mob, out_dir=tmp_path, verbose=False,
    )
    assert result["scan"]["converged"]
    assert len(steps) == calls
    np.testing.assert_array_equal(g_mob.coords3d[:3], g_ref.coords3d[:3])
