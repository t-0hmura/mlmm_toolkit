"""Batch the same graphs and conservative forces used by the ORB ASE calculator."""

from __future__ import annotations


def orb_force_batch(calculator, model):
    """Return an Atoms-list predictor when the installed ORB graph API supports it."""
    force_key = getattr(model, "grad_forces_name", None)
    predict = getattr(model, "predict", None)
    if not force_key or not callable(predict):
        return None

    adapter = getattr(calculator, "adapter", None)
    if adapter is not None:
        if not callable(getattr(adapter, "batch", None)):
            return None
        graph = adapter.from_ase_atoms
        batch_graphs = adapter.batch
        graph_kwargs = {}
    elif hasattr(calculator, "system_config"):
        try:
            from orb_models.forcefield.atomic_system import ase_atoms_to_atom_graphs as graph
            from orb_models.forcefield.base import batch_graphs
        except ImportError:
            return None
        graph_kwargs = {"system_config": calculator.system_config}
    else:
        return None

    graph_kwargs.update(
        max_num_neighbors=calculator.max_num_neighbors,
        edge_method=calculator.edge_method,
        half_supercell=calculator.half_supercell,
        device=calculator.device,
    )

    def forces(atoms_list):
        graphs = [graph(atoms, **graph_kwargs) for atoms in atoms_list]
        batch = batch_graphs(graphs).to(calculator.device)
        return predict(batch)[force_key].detach()

    return forces
