"""A flatten branch without an optimizer (failed initial MM relaxation) can be scored."""

import ast
from pathlib import Path

import numpy as np
import torch

from mlmm.workflows import tsopt


def _branch_score():
    tree = ast.parse(Path(tsopt.__file__).read_text())
    node = next(
        n for n in ast.walk(tree)
        if isinstance(n, ast.FunctionDef) and n.name == "_flatten_branch_score"
    )
    module = ast.Module(body=[node], type_ignores=[])
    env = dict(vars(tsopt))
    env.update(np=np, torch=torch, neg_freq_thresh_cm=5.0)
    exec(compile(module, tsopt.__file__, "exec"), env)
    return env["_flatten_branch_score"]


def test_branch_without_optimizer_scores_as_not_converged():
    score = _branch_score()
    missing = score({
        "optimizer": None, "freqs": np.asarray([], dtype=float),
        "projection": {}, "n_imag": 0, "converged": False,
    })
    assert missing == (1, 1, 1, 0.0, float("inf"))


def test_converged_branch_ranks_before_branch_without_optimizer():
    score = _branch_score()

    class Optimizer:
        forces = [np.asarray([1.0e-4, -2.0e-4])]
        _last_exact_target_mode_is_negative = True

    converged = score({
        "optimizer": Optimizer(), "freqs": np.asarray([-300.0, 20.0]),
        "projection": {}, "n_imag": 1, "converged": True,
    })
    missing = score({
        "optimizer": None, "freqs": np.asarray([], dtype=float),
        "projection": {}, "n_imag": 0, "converged": False,
    })
    assert converged < missing
