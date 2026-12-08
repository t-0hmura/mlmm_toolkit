from pathlib import Path

import pytest
import torch

from hessian_ff import loaders


def _reference_pairs(natom, excluded_keys, keys14):
    """Original full-triangle algorithm, retained for exact comparison."""
    ti, tj = torch.triu_indices(natom, natom, offset=1)
    keys = ti * natom + tj
    mask = torch.ones_like(keys, dtype=torch.bool)
    if excluded_keys.numel() > 0:
        mask &= ~torch.isin(keys, excluded_keys)
    if keys14.numel() > 0:
        mask &= ~torch.isin(keys, keys14)
    return ti[mask], tj[mask]


def _assert_pairs_equal(actual, expected):
    for indices, reference in zip(actual, expected):
        torch.testing.assert_close(indices, reference, rtol=0, atol=0)


@pytest.mark.parametrize("topology", ["complex.parm7", "p_complex.parm7"])
def test_loaded_pair_order_matches_reference(topology):
    path = Path(__file__).resolve().parent / "data" / "small" / topology
    system = loaders.load_system(path)
    raw = loaders.read_prmtop_with_parmed(path)
    natom = system.natom
    excluded = loaders._build_excluded_pair_keys(
        natom, raw["NUMBER_EXCLUDED_ATOMS"], raw["EXCLUDED_ATOMS_LIST"]
    )
    keys14 = system.pair14_i * natom + system.pair14_j
    _assert_pairs_equal(
        (system.pair_i, system.pair_j), _reference_pairs(natom, excluded, keys14)
    )


@pytest.mark.parametrize(
    "natom,excluded,one_four",
    [
        (0, [], []),
        (1, [], []),
        (2, [], []),
        (2, [1], []),
        (2, [], [1]),
        (8, [], []),
        (8, [15, 1, 15, -1, 0, 8, 64], [5, 15, 5]),
    ],
)
def test_synthetic_pair_order_matches_reference(natom, excluded, one_four):
    excluded_keys = torch.tensor(excluded, dtype=torch.int64)
    keys14 = torch.tensor(one_four, dtype=torch.int64)
    _assert_pairs_equal(
        loaders._build_general_pairs(natom, excluded_keys, keys14),
        _reference_pairs(natom, excluded_keys, keys14),
    )


def test_pair_blocks_preserve_order_across_exclusions(monkeypatch):
    natom = 7
    # Omit pairs on both sides of the row 1/2 boundary and all of the
    # final block (rows 4/5).
    excluded_keys = torch.tensor([1 * natom + 6, 2 * natom + 3, 4 * natom + 5])
    keys14 = torch.tensor([1 * natom + 2, 2 * natom + 6, 4 * natom + 6, 5 * natom + 6])
    expected = _reference_pairs(natom, excluded_keys, keys14)
    monkeypatch.setattr(loaders, "_GENERAL_PAIR_BLOCK_SIZE", 2 * natom)
    triu_indices = torch.triu_indices
    block_sizes = []

    def track_block(*args, **kwargs):
        block = triu_indices(*args, **kwargs)
        block_sizes.append(block.shape[1])
        return block

    monkeypatch.setattr(torch, "triu_indices", track_block)
    actual = loaders._build_general_pairs(natom, excluded_keys, keys14)
    _assert_pairs_equal(actual, expected)
    assert block_sizes == [11, 7, 3]
