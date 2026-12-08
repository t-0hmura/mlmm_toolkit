"""A compiled UMA model compiles each graph once per run.

Real UMA checkpoint on CUDA. One round is a prediction with forces, an
energy-only prediction and a finite-difference Hessian whose last batch holds
fewer pairs than the others; the second round, at a new geometry, must not
compile again.
"""

import logging
import re

import pytest
import torch

pytestmark = [pytest.mark.gpu, pytest.mark.slow, pytest.mark.timeout(1800)]


class _Recompiles(logging.Handler):
    def __init__(self):
        super().__init__(logging.DEBUG)
        self.reasons = []

    def emit(self, record):
        message = record.getMessage()
        if message.startswith("Recompiling function"):
            self.reasons.append(message)


@pytest.fixture
def recompiles():
    torch._logging.set_logs(recompiles=True)
    logger = logging.getLogger("torch._dynamo.guards")
    handler = _Recompiles()
    logger.addHandler(handler)
    try:
        yield handler.reasons
    finally:
        logger.removeHandler(handler)
        torch._logging.set_logs()


def test_compiled_uma_compiles_each_graph_once(monkeypatch, recompiles):
    if not torch.cuda.is_available():
        pytest.skip("needs CUDA")
    pytest.importorskip("fairchem.core")
    from ase.build import molecule

    from mlmm.backends import mlmm_calc
    from mlmm.core.compile_policy import find_compiler

    if find_compiler("cuda") is None:
        pytest.skip("torch.compile needs a C compiler")
    device = torch.device("cuda")
    try:
        backend = mlmm_calc._UMABackend(ml_device=device, compile_model=True)
    except Exception as exc:  # no checkpoint access on this machine
        pytest.skip(f"UMA checkpoint unavailable: {exc}")
    assert backend._compiled

    atoms = molecule("CH3CH2OCH3")
    freeze = [0, 1, 2, 3, 4]  # 21 active DOFs: an odd count leaves a short last batch
    backend.eval(atoms.copy(), need_grad=True)

    # Size the batches from a measured single prediction: four pairs (or two).
    torch.cuda.empty_cache()
    before = torch.cuda.memory_allocated(device)
    torch.cuda.reset_peak_memory_stats(device)
    backend._fd_force_batch(atoms)([atoms.get_positions()])
    peak = torch.cuda.max_memory_allocated(device) - before
    monkeypatch.setattr(mlmm_calc, "deterministic_batch_budget", lambda _device: 9 * peak)

    def one_round(geometry):
        backend.eval(geometry.copy(), need_grad=True)
        backend.energy(geometry.copy())
        hessian = backend.hessian_fd(geometry.copy(), freeze, dtype=torch.float64, device=device)
        assert torch.isfinite(hessian).all()

    one_round(atoms)
    first_round = len(recompiles)
    moved = atoms.copy()
    moved.positions[5:] += 0.01
    one_round(moved)

    assert recompiles[first_round:] == []
    for reason in recompiles:
        # Only the change from one structure to a full batch may add graphs.
        for expected in re.findall(r"size mismatch at index 0\. expected (\d+),", reason):
            assert expected == "1", reason
        # Every prediction runs in one grad mode; only FAIR-Chem's
        # conditional_grad wrapper (cls_method) switches it inside the model.
        assert "grad_mode" not in reason or reason.startswith("Recompiling function cls_method"), reason
