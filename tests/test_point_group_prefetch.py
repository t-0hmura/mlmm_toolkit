"""Background point-group detection returns exactly the synchronous result."""

import threading

import numpy as np
import pytest

import thermoanalysis.QCData as qcdata
from thermoanalysis.QCData import (
    PointGroupPrefetch,
    detect_point_group_and_symmetry_number,
)

STRUCTURES = [
    ([8, 1, 1], [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]]),
    (
        [6, 1, 1, 1, 1],
        [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [-1.0, -1.0, 1.0],
         [-1.0, 1.0, -1.0], [1.0, -1.0, -1.0]],
    ),
    ([1, 1], [[0.0, 0.0, -0.37], [0.0, 0.0, 0.37]]),
    ([1], [[0.0, 0.0, 0.0]]),
    # CHFClBr: no symmetry, pymsym raises and the detector falls back to C1.
    (
        [6, 1, 9, 17, 35],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 1.09], [1.33, 0.0, -0.45],
         [-0.86, 1.45, -0.55], [-0.95, -1.63, -0.62]],
    ),
    ([0], [[0.0, 0.0, 0.0]]),
]


@pytest.mark.parametrize("atomic_numbers,coords3d", STRUCTURES)
def test_prefetch_matches_synchronous_detection(atomic_numbers, coords3d):
    expected = detect_point_group_and_symmetry_number(atomic_numbers, coords3d)
    prefetch = PointGroupPrefetch(atomic_numbers, np.asarray(coords3d))
    assert prefetch.result(atomic_numbers, np.asarray(coords3d)) == expected


def test_random_cluster_matches_synchronous_detection():
    rng = np.random.default_rng(7)
    numbers = rng.choice([1, 6, 7, 8, 16], size=400)
    coords = rng.normal(scale=8.0, size=(400, 3))
    expected = detect_point_group_and_symmetry_number(numbers, coords)
    assert PointGroupPrefetch(numbers, coords).result(numbers, coords) == expected


def test_prefetch_snapshot_ignores_later_in_place_changes(monkeypatch):
    seen = []
    original = qcdata.detect_point_group_and_symmetry_number

    def detect(atomic_numbers, coords3d):
        seen.append(np.array(coords3d, copy=True))
        return original(atomic_numbers, coords3d)

    monkeypatch.setattr(qcdata, "detect_point_group_and_symmetry_number", detect)
    numbers = [8, 1, 1]
    coords = np.array([[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]])
    prefetch = PointGroupPrefetch(numbers, coords)
    prefetch._thread.join()
    coords[1, 2] = 0.3  # the structure changed after the prefetch started

    assert prefetch.result(numbers, coords) == original(numbers, coords)
    assert len(seen) == 2
    np.testing.assert_array_equal(seen[-1], coords)


def test_prefetch_reuses_the_background_result_for_identical_input(monkeypatch):
    threads = []
    original = qcdata.detect_point_group_and_symmetry_number

    def detect(atomic_numbers, coords3d):
        threads.append(threading.current_thread().name)
        return original(atomic_numbers, coords3d)

    monkeypatch.setattr(qcdata, "detect_point_group_and_symmetry_number", detect)
    numbers, coords = STRUCTURES[0]
    result = PointGroupPrefetch(numbers, np.asarray(coords)).result(
        numbers, np.asarray(coords)
    )

    assert result == ("C2v", 2, "auto")
    assert threads == ["point-group-prefetch"]


def test_prefetch_reraises_input_errors_in_the_caller(monkeypatch):
    prefetch = PointGroupPrefetch([8, 1], [[0.0, 0.0, 0.0]])
    with pytest.raises(ValueError, match="same atoms"):
        prefetch.result([8, 1], [[0.0, 0.0, 0.0]])
