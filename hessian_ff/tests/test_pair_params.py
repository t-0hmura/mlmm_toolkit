from pathlib import Path

import pytest
import torch

from hessian_ff.constants import COULOMB_K
from hessian_ff.forcefield import ForceFieldTorch
from hessian_ff.loaders import load_system
from hessian_ff.terms import nonbonded


def _reference_pair_params(term, ii, jj, inv_scee, inv_scnb):
    """Original coefficient builder, evaluated on the complete pair list."""
    dtype = term.charge.dtype
    if ii.numel() == 0:
        z = torch.zeros((0,), dtype=dtype, device=term.charge.device)
        return z, z, z, z

    qq = term.charge[ii] * term.charge[jj]
    coul = qq * float(COULOMB_K)
    if inv_scee is not None and inv_scee.numel() > 0:
        coul = coul * inv_scee.to(dtype=dtype)

    a12 = torch.zeros_like(coul)
    b6 = torch.zeros_like(coul)
    b10 = torch.zeros_like(coul)

    ti = term.atom_type[ii]
    tj = term.atom_type[jj]
    raw = term.nb_index[ti, tj]

    lj_mask = raw > 0
    if bool(torch.any(lj_mask)):
        lj_idx = raw[lj_mask] - 1
        a = term.lj_acoef.index_select(0, lj_idx)
        b = term.lj_bcoef.index_select(0, lj_idx)
        if inv_scnb is not None and inv_scnb.numel() > 0:
            s = inv_scnb[lj_mask].to(dtype=dtype)
            a = a * s
            b = b * s
        a12.index_put_((lj_mask,), a)
        b6.index_put_((lj_mask,), b)

    hb_mask = raw < 0
    if bool(torch.any(hb_mask)) and term.hb_acoef.numel() > 0 and term.hb_bcoef.numel() > 0:
        hb_idx_full = (-raw[hb_mask]) - 1
        valid = (
            (hb_idx_full >= 0)
            & (hb_idx_full < term.hb_acoef.numel())
            & (hb_idx_full < term.hb_bcoef.numel())
        )
        if bool(torch.any(valid)):
            hb_pos = torch.nonzero(hb_mask, as_tuple=False).reshape(-1)[valid]
            hb_idx = hb_idx_full[valid]
            a = term.hb_acoef.index_select(0, hb_idx)
            b = term.hb_bcoef.index_select(0, hb_idx)
            if inv_scnb is not None and inv_scnb.numel() > 0:
                s = inv_scnb[hb_pos].to(dtype=dtype)
                a = a * s
                b = b * s
            a12.index_put_((hb_pos,), a)
            b10.index_put_((hb_pos,), b)

    return coul, a12, b6, b10


def _assert_stored_coefficients_match_reference(term):
    for prefix, ii, jj, scee, scnb in (
        ("pair", term.pair_i, term.pair_j, None, None),
        ("pair14", term.pair14_i, term.pair14_j, term.pair14_inv_scee, term.pair14_inv_scnb),
    ):
        expected = _reference_pair_params(term, ii, jj, scee, scnb)
        for name, reference in zip(("coul", "a12", "b6", "b10"), expected):
            actual = getattr(term, f"{prefix}_{name}_coeff")
            assert actual.shape == reference.shape
            assert actual.dtype == reference.dtype
            # Comparing bytes also distinguishes positive and negative zero.
            assert torch.equal(actual.view(torch.uint8), reference.view(torch.uint8))


@pytest.mark.parametrize("topology", ["complex.parm7", "p_complex.parm7"])
def test_loaded_pair_coefficients_match_reference(topology, monkeypatch):
    path = Path(__file__).resolve().parent / "data" / "small" / topology
    monkeypatch.setattr(nonbonded, "_PAIR_PARAM_BLOCK_SIZE", 251)
    term = ForceFieldTorch(load_system(path)).nonbonded
    _assert_stored_coefficients_match_reference(term)


@pytest.mark.parametrize("dtype", [torch.float32, torch.float64])
@pytest.mark.parametrize("pair_count", [0, 4, 5, 15])
def test_mixed_pair_coefficients_match_reference_across_blocks(dtype, pair_count, monkeypatch):
    block_size = 4
    monkeypatch.setattr(nonbonded, "_PAIR_PARAM_BLOCK_SIZE", block_size)
    fill_block = nonbonded.NonbondedTerm._fill_pair_params_block
    block_sizes = []

    def track_block(self, ii, *args):
        block_sizes.append(ii.numel())
        return fill_block(self, ii, *args)

    monkeypatch.setattr(nonbonded.NonbondedTerm, "_fill_pair_params_block", track_block)
    ii, jj = torch.triu_indices(6, 6, offset=1)[:, :pair_count]
    term = nonbonded.NonbondedTerm(
        natom=6,
        charge=torch.tensor([-0.0, 0.25, -0.5, 0.625, -0.75, 0.3], dtype=dtype),
        atom_type=torch.tensor([0, 1, 2, 0, 1, 2]),
        lj_acoef=torch.tensor([0.0, 2.3], dtype=dtype),
        lj_bcoef=torch.tensor([0.1, 3.7], dtype=dtype),
        hb_acoef=torch.tensor([1.3, 0.0, 2.7], dtype=dtype),
        hb_bcoef=torch.tensor([1.1, 2.9], dtype=dtype),
        # Includes LJ, valid H-bond, out-of-range H-bond, and zero entries.
        nb_index=torch.tensor([[1, -1, 0], [-1, 2, -3], [0, -3, -2]]),
        pair_i=ii,
        pair_j=jj,
        pair14_i=ii,
        pair14_j=jj,
        pair14_inv_scee=torch.linspace(0.3, 1.1, pair_count, dtype=torch.float64),
        pair14_inv_scnb=torch.linspace(-0.4, 1.2, pair_count, dtype=torch.float64),
    )
    _assert_stored_coefficients_match_reference(term)
    expected_sizes = [min(block_size, pair_count - start) for start in range(0, pair_count, block_size)]
    assert block_sizes == expected_sizes * 2
