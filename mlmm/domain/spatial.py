"""Distance-based atom selection."""

import numpy as np
from scipy.spatial import cKDTree


def within_distance_cutoff(
    positions: np.ndarray, centers: np.ndarray, cutoff: float
) -> np.ndarray:
    """Select rows within the inclusive cutoff of any center."""
    distances, _ = cKDTree(centers).query(positions)
    within = distances <= cutoff
    if np.isfinite(cutoff) and cutoff > 0:
        # Recheck near the boundary with the original NumPy distance formula.
        # The tree and NumPy can round a distance differently at the cutoff.
        tolerance = 8 * np.finfo(float).eps
        boundary = np.flatnonzero(np.isclose(distances, cutoff, rtol=tolerance, atol=0))
        for i in boundary:
            within[i] = np.min(np.linalg.norm(centers - positions[i], axis=1)) <= cutoff
    return within
