"""G9: the MM kernels let a second Python thread make progress."""

import sys
import time
from threading import Event, Thread

import pytest
import torch

from hessian_ff.native.loader import (
    get_analytical_hessian_extension,
    get_bonded_extension,
    get_nonbonded_extension,
)


@pytest.fixture
def single_torch_thread():
    previous = torch.get_num_threads()
    torch.set_num_threads(1)
    try:
        yield
    finally:
        torch.set_num_threads(previous)


def _assert_thread_progress(native_call, *args, attempts=50):
    ready = Event()
    stop = Event()
    count = 0

    def tick():
        nonlocal count
        ready.set()
        while not stop.is_set():
            count += 1
            # Sleeping drops the GIL, so the main thread gets it back at once.
            time.sleep(0.0005)

    ticker = Thread(target=tick)
    previous_interval = sys.getswitchinterval()
    # With a long switch interval the main thread keeps the GIL while it runs
    # Python, so the ticker can only advance while the native call releases it.
    sys.setswitchinterval(10.0)
    progressed = False
    try:
        ticker.start()
        try:
            ready.wait()
            # A busy machine may not schedule the ticker during one call; retry.
            for _ in range(attempts):
                before = count
                result = native_call(*args)
                after = count
                # Destroying returned tensors can also release the GIL.
                del result
                if after > before:
                    progressed = True
                    break
        finally:
            stop.set()
            ticker.join()
    finally:
        sys.setswitchinterval(previous_interval)

    assert progressed, f"Python ticker stalled during {native_call.__name__}"


@pytest.mark.parametrize(
    ("load_extension", "hessian"),
    [(get_nonbonded_extension, False), (get_analytical_hessian_extension, True)],
    ids=["nonbonded", "analytical-hessian"],
)
def test_nonbonded_native_call_releases_gil(load_extension, hessian, single_torch_thread):
    extension = load_extension()
    if extension is None:
        pytest.skip(f"{load_extension.__name__} could not build or load the extension")

    # Repeat a pair to keep one native call busy without allocating a large Hessian.
    pair_count = 200_000 if hessian else 2_000_000
    coords = torch.tensor([[0., 0., 0.], [1.5, 0., 0.]], dtype=torch.float64)
    empty_index = torch.empty(0, dtype=torch.int64)
    empty_param = coords.new_empty((0,))
    pair_args = (
        coords,
        coords.new_tensor([1., -1.]),  # charge
        torch.zeros(2, dtype=torch.int64),  # atom_type
        coords.new_tensor([1.]),  # lj_acoef
        coords.new_tensor([0.5]),  # lj_bcoef
        empty_param, empty_param,  # hydrogen-bond coefficients
        torch.ones((1, 1), dtype=torch.int64),  # nb_index
        torch.zeros(pair_count, dtype=torch.int64),  # pair_i
        torch.ones(pair_count, dtype=torch.int64),  # pair_j
    )
    if hessian:
        _assert_thread_progress(
            extension.nonbonded_hessian, coords.new_zeros((6, 6)), *pair_args,
            None, None, torch.arange(2),
        )
    else:
        _assert_thread_progress(
            extension.nonbonded_energy_force, *pair_args, empty_index, empty_index,
            empty_param, empty_param, True, pair_count,
        )


def test_bonded_native_call_releases_gil(single_torch_thread):
    extension = get_bonded_extension()
    if extension is None:
        pytest.skip("native bonded extension could not be built or loaded")

    coords = torch.tensor([[0., 0., 0.], [1.5, 0., 0.]], dtype=torch.float64)
    bond_count = 2_000_000
    empty_index = torch.empty(0, dtype=torch.int64)
    empty_param = coords.new_empty((0,))
    _assert_thread_progress(
        extension.bonded_energy_force,
        coords,
        torch.zeros(bond_count, dtype=torch.int64),
        torch.ones(bond_count, dtype=torch.int64),
        coords.new_full((bond_count,), 50.),
        coords.new_ones((bond_count,)),
        *([empty_index] * 3), *([empty_param] * 2),  # angle
        *([empty_index] * 4), *([empty_param] * 3),  # dihedral
        *([empty_index] * 7), empty_param, empty_index, coords.new_empty((0, 16)),  # CMAP
    )
