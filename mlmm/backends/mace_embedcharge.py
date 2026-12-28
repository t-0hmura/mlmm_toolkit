"""Native MACE-POLAR embedding using graph_longrange's external-source operators."""

from __future__ import annotations

from contextlib import contextmanager
import threading

import numpy as np
import torch
from ase import Atoms


def _grad(output, inputs):
    """Gradients of ``output`` with the graph kept; zeros for inputs it does not depend on."""
    if not output.requires_grad:
        return [torch.zeros_like(x) for x in inputs]
    values = torch.autograd.grad(output, inputs, retain_graph=True, allow_unused=True)
    return [torch.zeros_like(x) if g is None else g for g, x in zip(values, inputs)]


def _monopole_field(basis, source_feats, cache):
    from graph_longrange.external_source_realspace import (
        batch_bipartite_pairs, charges_features_from_bipartite_graph,
    )

    src, src_batch = cache["src_positions"], cache["src_batch"]
    tgt, tgt_batch = cache["tgt_positions"], cache["tgt_batch"]
    if basis.projection_max_l == 1:
        tgt = tgt.repeat_interleave(4, dim=0)
        tgt[1::4] += basis.x
        tgt[2::4] += basis.y
        tgt[3::4] += basis.z
        tgt_batch = tgt_batch.repeat_interleave(4)
    scalar = charges_features_from_bipartite_graph(
        source_feats[..., 0].flatten(),
        src, tgt, batch_bipartite_pairs(src_batch, tgt_batch), len(tgt),
        basis.total_width_factors.unsqueeze(0),
    )
    if basis.projection_max_l == 0:
        return basis.l0_factors * scalar
    radial = basis.num_radial
    result = tgt.new_zeros((len(tgt) // 4, 4 * radial))
    result[:, :radial] = basis.l0_factors * scalar[0::4]
    for axis, displaced in enumerate((2, 3, 1)):
        result[:, radial + axis::3] = basis.l1_factors * (scalar[displaced::4] - scalar[0::4])
    return result


class MACEPolarEmbedding:
    """MACE-POLAR energy of the ML atoms in the field of the MM point charges.

    One model evaluation gives the energy and the forces on the ML atoms and on
    the charges. The interaction between the charges is not included.
    """

    def __init__(self, calculator, *, hessian_step=1e-3):
        try:
            from graph_longrange.external_source_energy import GTOElectrostaticExternalSourceEnergy
            from graph_longrange.external_source_features import GTOElectrostaticExternalSourceFeatures
        except ImportError as exc:
            raise ImportError(
                "Native MACE-POLAR embedding requires graph-longrange >= 0.4.4: "
                "pip install 'mace-torch[polar]>=0.3.17' 'graph-longrange>=0.4.4'"
            ) from exc

        models = calculator.models
        if len(models) != 1 or type(models[0]).__name__ != "PolarMACE":
            raise ValueError("Native embedding requires a single PolarMACE model")
        if getattr(calculator, "use_compile", False):
            raise ValueError("Native MACE-POLAR embedding requires an uncompiled calculator")
        self.calculator, self.model = calculator, models[0]
        self.hessian_step = float(hessian_step)
        if not np.isfinite(self.hessian_step) or self.hessian_step <= 0:
            raise ValueError("Embedding Hessian step must be positive and finite")
        # MACE-POLAR evaluates only the interaction of Gaussian charges of this
        # width (Å); its short-range electrostatics is in the local terms, which
        # do not see the MM atoms.
        self.smearing_width = float(self.model.coulomb_energy.density_smearing_width)
        self._lock = threading.RLock()
        self._energy = GTOElectrostaticExternalSourceEnergy.from_energy(self.model.coulomb_energy)
        self._features = GTOElectrostaticExternalSourceFeatures.from_features(
            self.model.electric_potential_descriptor, external_scale=0.5,
        )
        self._use_realspace_monopoles()

    def _use_realspace_monopoles(self):
        # The external region has monopoles. Keep the ML dipoles and the
        # receive-side field basis, which still need their displaced charges.
        features = self._features
        if hasattr(features, "_forward_dynamic_source_target_realspace"):
            basis = features.base.realspace_features
            features._forward_dynamic_source_target_realspace = (
                lambda source_feats, cache: _monopole_field(basis, source_feats, cache)
            )
        cross = self._energy.cross
        if hasattr(cross, "_forward_realspace"):
            realspace = cross._forward_realspace

            def monopole_cross(source_feats, source_positions, source_batch, target_feats,
                               target_positions, target_batch, num_graphs):
                return realspace(source_feats, source_positions, source_batch, target_feats[..., :1],
                                 target_positions, target_batch, num_graphs)

            cross._forward_realspace = monopole_cross

    @contextmanager
    def _connected(self):
        with self._lock, torch.enable_grad():
            energy, features = self.model.coulomb_energy, self.model.electric_potential_descriptor
            try:
                self.model.coulomb_energy = self._energy
                self.model.electric_potential_descriptor = self._features
                yield
            finally:
                self._energy.clear_external_sources()
                self._features.clear_external_sources()
                self.model.coulomb_energy = energy
                self.model.electric_potential_descriptor = features

    def _set_sources(self, *sources):
        for block in (self._energy, self._features):
            block.set_external_sources(*sources)

    def _inputs(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity, forces):
        """Tensors of one evaluation: ML graph and positions, charge features, positions and batch."""
        x = np.asarray(coordinates, dtype=float).reshape(len(symbols), 3)
        y = np.asarray(mm_coordinates, dtype=float).reshape(-1, 3)
        q = np.asarray(charges, dtype=float).reshape(-1)
        if len(q) != len(y) or not all(np.isfinite(v).all() for v in (x, y, q)):
            raise ValueError("Embedding coordinates and charges must be finite with matching lengths")
        # Translate both regions together; PDB offsets must not enlarge the MACE box.
        origin = 0.5 * (x.min(axis=0) + x.max(axis=0))
        atoms = Atoms(symbols, positions=x - origin)
        atoms.info.update(charge=int(charge), spin=int(multiplicity))
        parameter = next(self.model.parameters())
        pos = torch.tensor(x - origin, dtype=parameter.dtype, device=parameter.device, requires_grad=forces)
        mm_pos = torch.tensor(y - origin, dtype=parameter.dtype, device=parameter.device, requires_grad=forces)
        env = pos.new_zeros((len(q), (self.model.atomic_multipoles_max_l + 1) ** 2))
        env[:, 0] = torch.as_tensor(q, dtype=pos.dtype, device=pos.device)
        batch = torch.zeros(len(q), dtype=torch.long, device=pos.device)
        graph = self.calculator._atoms_to_batch(atoms).to_dict()
        graph["positions"] = pos
        return graph, pos, env, mm_pos, batch

    def _model_energy(self, graph):
        return self.model(dict(graph), compute_force=False, training=False,
                          compute_stress=False, compute_virials=False)["energy"].sum()

    def evaluate(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity, *, need_forces=True):
        """Energy (eV) and forces (eV/Å) on ``[ML atoms, charges]``."""
        graph, pos, env, mm_pos, batch = self._inputs(
            symbols, coordinates, mm_coordinates, charges, charge, multiplicity, need_forces)
        with self._connected():
            self._set_sources(env, mm_pos, batch)
            energy = self._model_energy(graph)
            forces = None
            if need_forces:
                forces = -torch.cat(torch.autograd.grad(energy, (pos, mm_pos))).detach().cpu().numpy()
            result = float(energy.detach())
        if not np.isfinite(result) or (forces is not None and not np.isfinite(forces).all()):
            raise ValueError("MACE-POLAR embedding returned non-finite energy or forces")
        return result, forces

    def hessian(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity, *,
                rows=None, frozen=(), mode="approx"):
        """Hessian (eV/Å²) on ``[ML atoms, charges in rows]``; zero for the ``frozen`` ML atoms.

        ``full`` displaces the ML atoms and the charges. ``approx`` displaces the
        ML atoms and takes the MM-MM block for a fixed response of the ML region.
        ``analytical`` differentiates twice and gives the result of ``full``.
        """
        if mode not in ("full", "approx", "analytical"):
            raise ValueError(f"Unknown embedding Hessian mode {mode!r}")
        n, m = len(symbols), len(np.asarray(charges).reshape(-1))
        rows = list(range(m)) if rows is None else list(rows)
        if any(not isinstance(i, (int, np.integer)) or i < 0 or i >= m for i in rows) or len(set(rows)) != len(rows):
            raise ValueError("Embedding Hessian MM rows must be unique atom indices of the charges")
        free = [i for i in range(n) if i not in set(frozen)]
        args = symbols, coordinates, mm_coordinates, charges, charge, multiplicity
        if mode == "analytical":
            h = self._analytical_hessian(*args, rows, free)
        else:
            h = self._displaced_hessian(*args, rows, free, move_charges=mode == "full")
        kept = np.array([3 * i + c for i in [*free, *range(n, n + len(rows))] for c in range(3)], dtype=int)
        out = np.zeros_like(h)
        out[np.ix_(kept, kept)] = h[np.ix_(kept, kept)]
        if not np.isfinite(out).all():
            raise ValueError("MACE-POLAR embedding returned a non-finite Hessian")
        return 0.5 * (out + out.T)

    def _displaced_hessian(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity,
                           rows, free, *, move_charges):
        n = len(symbols)
        x = np.concatenate((np.reshape(coordinates, (n, 3)), np.reshape(mm_coordinates, (-1, 3)))).astype(float)
        active = [*range(n), *(n + i for i in rows)]
        h = np.zeros((3 * len(active), 3 * len(active)))

        def forces(moved):
            return self.evaluate(symbols, moved[:n], moved[n:], charges, charge, multiplicity)[1][active].reshape(-1)

        for column, atom in enumerate(active):
            if atom < n and atom not in free or atom >= n and not move_charges:
                continue
            for axis in range(3):
                plus, minus = x.copy(), x.copy()
                plus[atom, axis] += self.hessian_step
                minus[atom, axis] -= self.hessian_step
                h[:, 3 * column + axis] = (forces(minus) - forces(plus)) / (2 * self.hessian_step)
        if not move_charges:
            # The forces on the charges give the MM-ML block; its transpose is the ML-MM block.
            h[:3 * n, 3 * n:] = h[3 * n:, :3 * n].T
            blocks = self._charge_blocks(symbols, coordinates, mm_coordinates, charges, charge, multiplicity, rows)
            for j, block in enumerate(blocks):
                first = 3 * (n + j)
                h[first:first + 3, first:first + 3] = block
        return h

    @contextmanager
    def _recorded(self, independent_field_below=None):
        """Record the potential of the charges at the ML atoms, optionally as an independent variable."""
        external_field = self._features._external_field
        record = {}

        def field(geometry):
            value = external_field(geometry)
            if independent_field_below is not None and value.numel() < independent_field_below:
                record.update(geometry=geometry, field=value.detach().requires_grad_(True))
                return record["field"]
            record.update(geometry=geometry, field=value)
            return value

        hook = self._energy.cross.register_forward_pre_hook(
            lambda _module, _args, kwargs: record.update(cross=dict(kwargs)), with_kwargs=True)
        self._features._external_field = field
        try:
            yield record
        finally:
            hook.remove()
            del self._features._external_field

    @staticmethod
    def _detached(items):
        return {k: v.detach() if isinstance(v, torch.Tensor) else v for k, v in items.items()}

    def _charge_blocks(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity, rows, chunk=1024):
        """MM-MM Hessian for a fixed response of the ML region, as one 3x3 block per charge.

        The charges reach the energy through their potential at the ML atoms and
        through their interaction with the ML density. Both are sums over the
        charges. With the derivative of the energy with respect to that potential
        and the ML density held at their values, the energy is linear in these
        sums and the charges do not couple; the change of the ML density with a
        moving charge is left out.
        """
        graph, _, env, mm_pos, batch = self._inputs(
            symbols, coordinates, mm_coordinates, charges, charge, multiplicity, True)
        blocks = []
        with self._connected():
            self._set_sources(env, mm_pos, batch)
            with self._recorded() as record:
                energy = self._model_energy(graph)
            slope = torch.autograd.grad(energy, record["field"])[0]
            geometry, cross = self._detached(record["geometry"]), self._detached(record["cross"])
            del energy, record
            index = torch.as_tensor(rows, dtype=torch.long, device=mm_pos.device)
            for part in torch.split(index, chunk):
                y = mm_pos.detach()[part].requires_grad_(True)
                blocks.append(self._block_diagonal(geometry, cross, slope, env[part], y, batch[part]).cpu().numpy())
        return np.concatenate(blocks) if blocks else np.zeros((0, 3, 3))

    def _block_diagonal(self, geometry, cross, slope, env, y, batch):
        """Second derivatives of a sum over charges at ``y``, one 3x3 block per charge."""
        if not len(y):
            return y.new_zeros((0, 3, 3))
        self._set_sources(env, y, batch)
        linear = (slope * self._features._external_field(geometry)).sum() + self._energy.cross(**{
            **cross, "target_feats": env, "target_positions": y, "target_batch": batch}).sum()
        gradient = torch.autograd.grad(linear, y, create_graph=True)[0]
        return torch.stack([_grad(gradient[:, axis].sum(), [y])[0] for axis in range(3)], dim=1).detach()

    def _analytical_hessian(self, symbols, coordinates, mm_coordinates, charges, charge, multiplicity, rows, free):
        """Second derivatives by autograd, with the potential V of the charges as an independent variable.

        E(x, V(x, y), y): x are the ML atoms, y the charges in ``rows``.
        Differentiate through the field V explicitly when it has fewer components than y.
        """
        graph, x, env, mm_pos, batch = self._inputs(
            symbols, coordinates, mm_coordinates, charges, charge, multiplicity, True)
        nx, index = x.numel(), torch.as_tensor(rows, dtype=torch.long, device=x.device)
        y = mm_pos.detach()[index].requires_grad_(True)
        ny = y.numel()
        with self._connected():
            self._set_sources(env, mm_pos.detach().index_put((index,), y), batch)
            with self._recorded(independent_field_below=ny) as record:
                energy = self._model_energy(graph)
            v, geometry = record["field"], record["geometry"]
            nv = v.numel()
            h = x.new_zeros((nx + ny, nx + ny))
            ml_dofs = [3 * atom + axis for atom in free for axis in range(3)]
            if ny <= nv:
                gx, gy = torch.autograd.grad(energy, (x, y), create_graph=True, allow_unused=True)
                for i in ml_dofs:
                    hx, hy = _grad(gx.reshape(-1)[i], (x, y))
                    h[i, :nx], h[i, nx:] = hx.flatten(), hy.flatten()
                if gy is not None:
                    for j, component in enumerate(gy.flatten()):
                        hx, hy = _grad(component, (x, y))
                        h[nx + j, :nx], h[nx + j, nx:] = hx.flatten(), hy.flatten()
                return h.detach().cpu().numpy()
            ex, ev = torch.autograd.grad(energy, (x, v), create_graph=True)
            # Rows [V] of the second derivatives: A = E_VV and C = [E_Vx, E_Vy].
            a, c = x.new_zeros((nv, nv)), x.new_zeros((nv, nx + ny))
            for i in ml_dofs:
                gx, gy = _grad(ex.reshape(-1)[i], [x, y])
                h[i, :nx], h[i, nx:] = gx.reshape(-1), gy.reshape(-1)
            for k in range(nv):
                gx, gv, gy = _grad(ev.reshape(-1)[k], [x, v, y])
                a[k], c[k, :nx], c[k, nx:] = gv.reshape(-1), gx.reshape(-1), gy.reshape(-1)
            slope, cross = ev.detach(), self._detached(record["cross"])
            del energy, ex, ev
            h[nx:, :nx] = h[:nx, nx:].T
            # V(x, y): the Jacobian J and the second derivatives weighted by E_V.
            field = self._features._external_field(geometry)
            jacobian = x.new_zeros((nv, nx + ny))
            for k in range(nv):
                gx, gy = _grad(field.reshape(-1)[k], [x, y])
                jacobian[k, :nx], jacobian[k, nx:] = gx.reshape(-1), gy.reshape(-1)
            sx = torch.autograd.grad((slope * field).sum(), x, create_graph=True)[0]
            for i in range(nx):
                gx, gy = _grad(sx.reshape(-1)[i], [x, y])
                h[i, :nx] += gx.reshape(-1)
                h[i, nx:] += gy.reshape(-1)
                h[nx:, i] += gy.reshape(-1)
            blocks = self._block_diagonal(self._detached(geometry), cross, slope, env[index],
                                          y.detach().requires_grad_(True), batch[index])
            for j, block in enumerate(blocks):
                first = nx + 3 * j
                h[first:first + 3, first:first + 3] += block
            mixed = c.T @ jacobian
            h = h + mixed + mixed.T + jacobian.T @ a @ jacobian
        return h.detach().cpu().numpy()
