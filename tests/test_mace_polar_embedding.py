"""MACE-POLAR embedding without model downloads: one evaluation per force, and the three Hessians."""
import sys
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from mlmm.backends.mace_embedcharge import MACEPolarEmbedding

ML = np.array([[.1, .2, .3], [.9, .1, .2]])
MM = np.array([[3., 1., .4], [-2., 2., .1], [.5, -2.5, 1.]])
ARGS = ["O", "H"], ML, MM, [.3, -.2, .5], 0, 1


class Cross(torch.nn.Module):
    """Interaction of the ML charges with the external charges."""
    def forward(self, *, source_feats, source_positions, target_feats, target_positions, target_batch):
        radius = torch.linalg.vector_norm(source_positions[:, None] - target_positions[None], dim=2)
        return (source_feats[:, None] * target_feats[None, :, 0] / radius).sum()


class Source(torch.nn.Module):
    def __init__(self, scale=1.):
        super().__init__()
        self.scale, self.external, self.cross = scale, None, Cross()

    @classmethod
    def from_energy(cls, energy):
        return cls()

    @classmethod
    def from_features(cls, features, external_scale):
        return cls(external_scale)

    def set_external_sources(self, features, positions, batch):
        self.external = (features, positions, batch)

    def clear_external_sources(self):
        self.external = None

    def _external_field(self, geometry):
        features, positions, _ = self.external
        radius = torch.linalg.vector_norm(geometry["node_positions"][:, None] - positions[None], dim=2)
        return (features[None, :, 0] / radius).sum(1)


class PolarMACE(torch.nn.Module):
    """ML charges that change with the potential of the external charges by ``response``."""
    atomic_multipoles_max_l = 1

    def __init__(self, response):
        super().__init__()
        self.parameter = torch.nn.Parameter(torch.tensor(1., dtype=torch.float64))
        self.coulomb_energy = Source()
        self.coulomb_energy.density_smearing_width = 1.5
        self.electric_potential_descriptor = Source()
        self.response, self.fail, self.calls = response, False, 0

    def forward(self, graph, **kwargs):
        self.calls += 1
        if self.fail:
            raise RuntimeError("model failure")
        x = graph["positions"]
        energy = .1 * torch.linalg.vector_norm(x[0] - x[-1]) ** 3
        source = self.coulomb_energy
        if source.external is not None:
            assert self.electric_potential_descriptor.scale == .5
            features, positions, batch = source.external
            potential = self.electric_potential_descriptor._external_field({"node_positions": x})
            charges = .3 + self.response * potential
            energy = energy + .1 * potential.sum() + self.response * (potential ** 2).sum()
            energy = energy + source.cross(source_feats=charges, source_positions=x, target_feats=features,
                                           target_positions=positions, target_batch=batch)
        return {"energy": energy.reshape(1)}


@pytest.fixture
def embedding(monkeypatch):
    monkeypatch.setitem(sys.modules, "graph_longrange.external_source_energy",
                        SimpleNamespace(GTOElectrostaticExternalSourceEnergy=Source))
    monkeypatch.setitem(sys.modules, "graph_longrange.external_source_features",
                        SimpleNamespace(GTOElectrostaticExternalSourceFeatures=Source))

    def build(response=.2):
        model = PolarMACE(response)
        return MACEPolarEmbedding(SimpleNamespace(
            models=[model], _atoms_to_batch=lambda atoms: SimpleNamespace(to_dict=lambda: {})))
    return build


def test_one_model_evaluation_gives_the_energy_and_all_forces(embedding):
    polar = embedding()
    energy, forces = polar.evaluate(*ARGS)
    assert polar.model.calls == 1
    x = np.concatenate((ML, MM))
    numerical = np.zeros_like(x)
    for i in range(x.size):
        values = []
        for step in (1e-5, -1e-5):
            moved = x.copy()
            moved.flat[i] += step
            values.append(polar.evaluate(ARGS[0], moved[:2], moved[2:], *ARGS[3:], need_forces=False)[0])
        numerical.flat[i] = (values[1] - values[0]) / 2e-5
    np.testing.assert_allclose(forces, numerical, atol=1e-8)
    polar.model.calls = 0
    polar.hessian(*ARGS, rows=[0], mode="approx")
    assert polar.model.calls == 2 * 3 * 2 + 1  # two ML atoms displaced, and one evaluation for the MM block
    polar.model.calls = 0
    polar.hessian(*ARGS, rows=[0], mode="full")
    assert polar.model.calls == 2 * 3 * 3
    polar.model.calls = 0
    polar.hessian(*ARGS, rows=[0], mode="analytical")
    assert polar.model.calls == 1


@pytest.mark.parametrize("response", [0., .2])
def test_the_three_hessians(embedding, response):
    polar = embedding(response)
    full, approx, exact = (polar.hessian(*ARGS, mode=mode) for mode in ("full", "approx", "analytical"))
    np.testing.assert_allclose(exact, full, atol=2e-7)
    np.testing.assert_allclose(approx[:6], full[:6], atol=2e-7)  # ML-ML and ML-MM
    same = np.kron(np.eye(3), np.ones((3, 3))) > 0
    assert not approx[6:, 6:][~same].any()
    if response:
        assert np.abs(full[6:, 6:][~same]).max() > 1e-4  # the response that approx leaves out
    else:
        np.testing.assert_allclose(approx, full, atol=2e-7)


@pytest.mark.parametrize("mode", ["full", "approx", "analytical"])
def test_hessian_rows_and_frozen_atoms(embedding, mode):
    polar = embedding()
    whole = polar.hessian(*ARGS, mode=mode)
    part = polar.hessian(*ARGS, rows=[2, 0], mode=mode)
    dofs = [*range(6), 12, 13, 14, 6, 7, 8]
    np.testing.assert_allclose(part, whole[np.ix_(dofs, dofs)], atol=1e-10)
    np.testing.assert_array_equal(part, part.T)
    frozen = polar.hessian(*ARGS, frozen=[0], mode=mode)
    assert not frozen[:3].any() and not frozen[:, :3].any()
    np.testing.assert_allclose(frozen[3:, 3:], whole[3:, 3:], atol=1e-10)
    for rows in ([3], [0, 0], [-1]):
        with pytest.raises(ValueError, match="rows"):
            polar.hessian(*ARGS, rows=rows, mode=mode)


def test_translation_and_zero_charges(embedding):
    polar = embedding()
    energy, forces = polar.evaluate(*ARGS)
    moved, moved_forces = polar.evaluate(ARGS[0], ML + 100, MM + 100, *ARGS[3:])
    assert moved == pytest.approx(energy, abs=1e-10)
    np.testing.assert_allclose(moved_forces, forces, atol=1e-10)
    _, zero = polar.evaluate(*ARGS[:3], [0., 0., 0.], 0, 1)
    np.testing.assert_array_equal(zero[2:], np.zeros((3, 3)))
    with pytest.raises(ValueError, match="matching lengths"):
        polar.evaluate(*ARGS[:3], [.1], 0, 1)


def test_modules_restored_and_sources_cleared_on_success_and_failure(embedding):
    polar = embedding()
    model = polar.model
    originals = model.coulomb_energy, model.electric_potential_descriptor

    def check():
        assert (model.coulomb_energy, model.electric_potential_descriptor) == originals
        assert polar._energy.external is polar._features.external is None
        assert "_external_field" not in vars(polar._features)
        assert not polar._energy.cross._forward_pre_hooks

    polar.evaluate(*ARGS)
    check()
    for mode in ("approx", "analytical"):
        polar.hessian(*ARGS, mode=mode)
        check()
    model.fail = True
    with pytest.raises(RuntimeError, match="model failure"):
        polar.evaluate(*ARGS)
    check()
    with pytest.raises(RuntimeError, match="model failure"):
        polar.hessian(*ARGS, mode="analytical")
    check()


def test_the_width_of_the_model_charges(embedding):
    assert embedding().smearing_width == 1.5


@pytest.mark.parametrize("mode", ["full", "approx", "analytical"])
def test_hessian_without_charges_in_the_hessian_region(embedding, mode):
    polar = embedding()
    np.testing.assert_allclose(
        polar.hessian(*ARGS, rows=[], mode=mode), polar.hessian(*ARGS, mode="full")[:6, :6], atol=2e-7)


def test_the_core_keeps_the_ml_block_and_hands_over_the_rest():
    """On the CPU, clearing the ML block of the coupling must not clear the ML Hessian."""
    from ase import Atoms

    from mlmm.backends.mlmm_calc import MLMMCore

    whole = np.arange(1., 82.).reshape(9, 9)
    core = SimpleNamespace(
        _ml_backend=SimpleNamespace(
            eval=lambda atoms, need_grad: (0., np.zeros((2, 3)), None),
            mm_forces=lambda: ([7, 5], None),
            embedded_hessian=lambda atoms, rows, frozen, analytical: (rows == [1]) * whole),
        backend_name="mace", _ml_hessian_mode="fd", _require_supported_hessian_mode=lambda: None,
        full_to_hess_active={5: 0}, H_dtype=torch.float64, ml_device=torch.device("cpu"))
    expected = whole.copy()
    out = MLMMCore._eval_ml_high(core, Atoms("H2"), [], need_forces=True, return_hessian=True)
    np.testing.assert_array_equal(out.H.numpy().reshape(6, 6), expected[:6, :6])
    coupling, indices = out.H_charges
    assert indices == [5] and not coupling[:6, :6].any()
    np.testing.assert_array_equal(coupling[6:], expected[6:])
    np.testing.assert_array_equal(coupling[:, 6:], expected[:, 6:])


def test_two_threads_leave_the_original_modules(embedding):
    from threading import Event, RLock, Thread

    class ObservedLock:
        def __init__(self):
            self.lock, self.inside, self.waiting = RLock(), Event(), Event()

        def __enter__(self):
            if self.inside.is_set():
                self.waiting.set()
            self.lock.acquire()

        def __exit__(self, *exc):
            self.lock.release()

    calculator = embedding()
    model = calculator.model
    original = model.coulomb_energy, model.electric_potential_descriptor
    calculator._lock = lock = ObservedLock()

    def first():
        with calculator._connected():
            lock.inside.set()
            assert lock.waiting.wait(5)

    def second():
        assert lock.inside.wait(5)
        with calculator._connected():
            pass

    threads = [Thread(target=target) for target in (first, second)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert (model.coulomb_energy, model.electric_potential_descriptor) == original
