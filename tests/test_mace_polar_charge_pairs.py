from dataclasses import dataclass
from types import SimpleNamespace
import sys

import torch

from mlmm.backends.mace_embedcharge import MACEPolarEmbedding


@dataclass
class Dipoles:
    projection_max_l = 1
    x = torch.tensor([0.1, 0., 0.], dtype=torch.float64)
    y = x.roll(1)
    z = x.roll(2)
    total_width_factors = torch.tensor([1.], dtype=torch.float64)
    l0_factors = 1.
    l1_factors = 1.
    num_radial = 1


def test_polar_realspace_uses_one_external_monopole_per_charge(monkeypatch):
    pair_sizes = []
    basis = Dipoles()

    def pairs(src_batch, tgt_batch):
        edge = torch.cartesian_prod(torch.arange(len(src_batch)), torch.arange(len(tgt_batch))).T
        pair_sizes.append(edge.shape[1])
        return edge

    def field(charges, src_positions, tgt_positions, edge, n_targets, widths):
        src, tgt = edge
        distance = (src_positions[src] - tgt_positions[tgt]).square().sum(1)
        return charges.new_zeros(n_targets, 1).index_add(
            0, tgt, (charges[src] * (-distance).exp())[:, None],
        )

    def expanded_field(source_feats, cache):
        src, tgt, src_batch, tgt_batch = (cache[key] for key in
                                          ("src_positions", "tgt_positions", "src_batch", "tgt_batch"))
        offsets = torch.stack((torch.zeros_like(basis.x), basis.x, basis.y, basis.z))
        displaced_src = (src[:, None] + offsets).reshape(-1, 3)
        displaced_tgt = (tgt[:, None] + offsets).reshape(-1, 3)
        edge = pairs(src_batch.repeat_interleave(4), tgt_batch.repeat_interleave(4))
        scalar = field(source_feats.flatten(), displaced_src, displaced_tgt, edge, len(displaced_tgt), None)
        return torch.cat((scalar[0::4], scalar[2::4] - scalar[0::4],
                          scalar[3::4] - scalar[0::4], scalar[1::4] - scalar[0::4]), dim=1)

    def cross(source_feats, source_positions, source_batch, target_feats,
              target_positions, target_batch, num_graphs):
        pair_sizes.append(len(target_feats.flatten()))
        return target_feats[:, 0] @ target_positions[:, 0]

    monkeypatch.setitem(sys.modules, "graph_longrange.external_source_realspace", SimpleNamespace(
        batch_bipartite_pairs=pairs, charges_features_from_bipartite_graph=field))
    monkeypatch.setitem(sys.modules, "graph_longrange.external_source_features", SimpleNamespace(
        GTOElectrostaticExternalSourceFeatures=SimpleNamespace(from_features=lambda *args, **kwargs:
            SimpleNamespace(base=SimpleNamespace(realspace_features=basis),
                            _forward_dynamic_source_target_realspace=expanded_field))))
    monkeypatch.setitem(sys.modules, "graph_longrange.external_source_energy", SimpleNamespace(
        GTOElectrostaticExternalSourceEnergy=SimpleNamespace(from_energy=lambda energy:
            SimpleNamespace(cross=SimpleNamespace(_forward_realspace=cross)))))

    class PolarMACE:
        coulomb_energy = SimpleNamespace(density_smearing_width=1.5)
        electric_potential_descriptor = None

    embedding = MACEPolarEmbedding(SimpleNamespace(models=[PolarMACE()]))
    positions = torch.tensor([[.2, .1, .3], [.4, .5, .6]], dtype=torch.float64, requires_grad=True)
    target = positions.detach() + .7
    batch = torch.zeros(2, dtype=torch.long)
    charges = positions.new_tensor([[.3, 0., 0., 0.], [-.2, 0., 0., 0.]])
    cache = dict(src_positions=positions, tgt_positions=target, src_batch=batch, tgt_batch=batch)
    reference = expanded_field(charges, cache)
    actual = embedding._features._forward_dynamic_source_target_realspace(charges, cache)
    torch.testing.assert_close(actual, reference, atol=1e-15, rtol=0.)
    torch.testing.assert_close(torch.autograd.grad(actual.sum(), positions)[0],
                               torch.autograd.grad(reference.sum(), positions)[0], atol=1e-15, rtol=0.)
    cross_args = (charges, target, batch, charges, positions, batch, 1)
    torch.testing.assert_close(embedding._energy.cross._forward_realspace(*cross_args), cross(*cross_args))
    assert pair_sizes == [64, 16, 2, 8]
