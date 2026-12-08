"""Line search along a flatten displacement.

The flatten loops of ``opt`` and ``tsopt`` choose the sign of each
displacement with a +/- ``flatten_amp_ang`` probe.  With
``flatten_line_search`` on, the chosen displacement is then extended in
``LINE_SEARCH_STEP_ANG`` increments while the energy keeps decreasing, up to
``flatten_line_search_max_amp_ang``.  When the first extension does not lower
the energy, the result equals the fixed-amplitude flatten.
"""

from __future__ import annotations

from typing import Callable, List, Tuple

import numpy as np

from pysisyphus.constants import BOHR2ANG

LINE_SEARCH_STEP_ANG = 0.10
LINE_SEARCH_MIN_GAIN_HA = 1.0e-6


def extend_along_mode(
    ref_coords: np.ndarray,
    unit_disp: np.ndarray,
    amp0_ang: float,
    e0: float,
    energy_at: Callable[[np.ndarray], float],
    *,
    max_amp_ang: float,
    step_ang: float = LINE_SEARCH_STEP_ANG,
    min_gain_ha: float = LINE_SEARCH_MIN_GAIN_HA,
) -> Tuple[float, float, List[Tuple[float, float]]]:
    """Extend a signed flatten displacement while the energy keeps decreasing.

    ``ref_coords`` are the Cartesian coordinates (bohr) before the flatten
    displacement, ``unit_disp`` the signed unit Cartesian direction and
    ``e0`` the energy at ``ref + amp0 * unit_disp``.  Returns the accepted
    amplitude (Å), its energy and the list of trial (amplitude, energy) pairs.
    """
    ref = np.asarray(ref_coords, dtype=float).reshape(-1)
    u = np.asarray(unit_disp, dtype=float).reshape(-1)
    best_amp, best_e = float(amp0_ang), float(e0)
    trials: List[Tuple[float, float]] = []
    amp = float(amp0_ang)
    while amp + step_ang <= float(max_amp_ang) + 1.0e-12:
        amp += float(step_ang)
        energy = float(energy_at(ref + (amp / BOHR2ANG) * u))
        trials.append((amp, energy))
        if energy < best_e - float(min_gain_ha):
            best_amp, best_e = amp, energy
        else:
            break
    return best_amp, best_e, trials
