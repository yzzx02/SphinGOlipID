"""Theoretical-mass tolerances and one-to-one fragment assignments."""
from __future__ import annotations

import bisect
import math
from typing import Callable, Sequence

from .models import ExperimentalPeak, FragmentRecord, FragmentMatch


def precursor_bounds(observed: float, ppm: float, da: float | None) -> tuple[float, float]:
    """Invert |observed - theoretical| <= theoretical * ppm / 1e6."""
    if da is not None:
        return observed - da, observed + da
    ratio = ppm * 1e-6
    lower = observed / (1 + ratio)
    upper = observed / (1 - ratio) if ratio < 1 else math.inf
    # The endpoints can move by one ULP in the forward multiplication and division.
    return math.nextafter(lower, -math.inf), math.nextafter(upper, math.inf)


def within_precursor_window(observed, theoretical, ppm, da=None):
    lower, upper = precursor_bounds(observed, ppm, da)
    return lower <= theoretical <= upper


def _resolve_conflicts(options):
    """Maximize cardinality first, then prefer stronger, closer centroids."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment

    masses = sorted({mz for candidates in options for mz in candidates})
    positions = {mz: i for i, mz in enumerate(masses)}
    n = len(options)
    # Extra columns allow unmatched fragments. One additional match outweighs
    # the entire intensity bonus attainable by the rest of the assignment.
    rewards = np.zeros((n, len(masses) + n))
    for i, candidates in enumerate(options):
        for mz, match in candidates.items():
            signal = min(1., max(0., match.experimental_peak.relative_intensity))
            rewards[i, positions[mz]] = n + 1 + signal + 1e-7 / (1 + match.mz_error * 1e6)
    rows, cols = linear_sum_assignment(rewards, maximize=True)
    return [options[i][masses[j]] for i, j in zip(rows, cols) if rewards[i, j] > 0]


def match_fragments(peaks: Sequence[ExperimentalPeak], fragments: Sequence[FragmentRecord],
                    window_for_mz: Callable[[float], float],
                    experimental_mz: Sequence[float] | None = None) -> list[FragmentMatch]:
    """Use each distinct measured m/z at most once in a sorted spectrum."""
    if experimental_mz is None:
        experimental_mz = [peak.mz for peak in peaks]
    options = []
    preferred = []
    for fragment in fragments:
        window = window_for_mz(fragment.mz)
        left = bisect.bisect_left(experimental_mz, fragment.mz - window)
        right = bisect.bisect_right(experimental_mz, fragment.mz + window)
        if left == right:
            continue
        candidates = {}
        for j in range(left, right):
            peak = peaks[j]
            old = candidates.get(peak.mz)
            if old is None or peak.relative_intensity > old.experimental_peak.relative_intensity:
                candidates[peak.mz] = FragmentMatch(fragment, peak, abs(peak.mz - fragment.mz))
        if candidates:
            options.append(candidates)
            preferred.append(max(candidates.values(), key=lambda m: (m.experimental_peak.relative_intensity, -m.mz_error)))
    if len({m.experimental_peak.mz for m in preferred}) == len(preferred):
        return preferred
    return _resolve_conflicts(options)

