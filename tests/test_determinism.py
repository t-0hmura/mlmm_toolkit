from __future__ import annotations

import click
import pytest
import torch
from click.testing import CliRunner

from mlmm.cli.common_options import add_deterministic_option


def test_environment_determinism_message_distinguishes_omitted_and_negative(
    monkeypatch,
) -> None:
    @click.command()
    @add_deterministic_option()
    def command() -> None:
        click.echo("ok")

    monkeypatch.setenv("MLMM_STRICT_DETERMINISTIC", "1")
    runner = CliRunner()

    omitted = runner.invoke(command, [])
    assert omitted.exit_code == 0
    assert "despite --no-deterministic" not in omitted.output

    negative = runner.invoke(command, ["--no-deterministic"])
    assert negative.exit_code == 0
    assert "despite --no-deterministic" in negative.output


def test_failed_shim_self_check_does_not_commit_state(monkeypatch) -> None:
    from mlmm.backends import _determinism

    original = torch.Tensor.index_reduce_
    monkeypatch.setattr(_determinism, "_DONE", False)
    monkeypatch.setattr(_determinism, "_ORIG_INDEX_REDUCE", None)
    monkeypatch.setattr(torch, "allclose", lambda *_args, **_kwargs: False)

    with pytest.raises(RuntimeError, match="shim is unsafe"):
        _determinism.setup_deterministic()

    assert _determinism._ORIG_INDEX_REDUCE is None
    assert _determinism.is_deterministic_active() is False
    assert torch.Tensor.index_reduce_ is original


def test_strict_setup_seeds_python_numpy_and_torch(monkeypatch) -> None:
    import numpy as np

    from mlmm.backends import _determinism

    calls: list[tuple[str, int]] = []
    monkeypatch.setattr(_determinism, "_DONE", False)
    monkeypatch.setattr(
        _determinism,
        "_ORIG_INDEX_REDUCE",
        torch.Tensor.index_reduce_,
    )
    monkeypatch.setattr(
        _determinism.random,
        "seed",
        lambda value: calls.append(("python", value)),
    )
    monkeypatch.setattr(
        np.random,
        "seed",
        lambda value: calls.append(("numpy", value)),
    )
    monkeypatch.setattr(
        torch,
        "manual_seed",
        lambda value: calls.append(("torch", value)),
    )
    monkeypatch.setattr(torch, "use_deterministic_algorithms", lambda *_a, **_k: None)
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)

    _determinism.setup_deterministic()

    assert calls == [("python", 0), ("numpy", 0), ("torch", 0)]


def test_strict_determinism_rejects_uma_ray_workers_before_loading(monkeypatch):
    from mlmm.backends import _determinism, mlmm_calc

    monkeypatch.setattr(_determinism, "_DONE", True)
    monkeypatch.setattr(mlmm_calc, "_UMABackend", lambda **kwargs: pytest.fail("model was loaded"))
    with pytest.raises(ValueError, match="deterministic.*uma-workers"):
        mlmm_calc._create_ml_backend("uma", workers=2, ml_device=torch.device("cpu"))


def test_failed_strict_setup_restores_process_state(monkeypatch):
    import os

    import numpy as np

    from mlmm.backends import _determinism

    original = torch.Tensor.index_reduce_
    cudnn = torch.backends.cudnn
    original_cpu_rng = torch.get_rng_state()
    monkeypatch.setattr(_determinism, "_DONE", False)
    monkeypatch.setattr(_determinism, "_ORIG_INDEX_REDUCE", None)
    monkeypatch.setattr(torch.Tensor, "index_reduce_", original)
    monkeypatch.setattr(cudnn, "deterministic", False)
    monkeypatch.setattr(cudnn, "benchmark", True)
    monkeypatch.delenv("CUBLAS_WORKSPACE_CONFIG", raising=False)
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    torch_state = (torch.are_deterministic_algorithms_enabled(),
                   torch.is_deterministic_algorithms_warn_only_enabled())
    manual_seed = torch.manual_seed

    def fail_seed(_seed):
        manual_seed(4)
        raise RuntimeError("injected")

    monkeypatch.setattr(torch, "manual_seed", fail_seed)
    try:
        with pytest.raises(RuntimeError):
            _determinism.setup_deterministic()
        assert torch.Tensor.index_reduce_ is original
        assert _determinism._ORIG_INDEX_REDUCE is None
        assert not _determinism.is_deterministic_active()
        assert "CUBLAS_WORKSPACE_CONFIG" not in os.environ
        assert not cudnn.deterministic and cudnn.benchmark
        assert torch.are_deterministic_algorithms_enabled() == torch_state[0]
        np.testing.assert_array_equal(torch.get_rng_state(), original_cpu_rng)
    finally:
        torch.set_rng_state(original_cpu_rng)
        torch.use_deterministic_algorithms(torch_state[0], warn_only=torch_state[1])
