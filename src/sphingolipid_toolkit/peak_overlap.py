"""Resolve isolated centWave duplicates on the same measured MS1 trace."""
from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.signal import find_peaks


def _pairs(peaks, ppm):
    """Only consider isolated pairs overlapping in both mass and most of the shorter RT interval."""
    lower, upper = peaks.mz_min.to_numpy(), peaks.mz_max.to_numpy()
    start, end = peaks.rt_min.to_numpy(), peaks.rt_max.to_numpy()
    center, mz = peaks.xcms_rt_min.to_numpy(), peaks.feature_mz.to_numpy()
    order = np.argsort(lower)
    limits = np.searchsorted(lower[order], upper, side="right")
    pairs = []
    degree = Counter()
    for k, i in enumerate(order):
        for j in order[k+1:limits[i]]:
            left, right = max(start[i], start[j]), min(end[i], end[j])
            if right <= left or right - left < 0.5 * min(end[i] - start[i], end[j] - start[j]):
                continue
            degree.update((i, j))
            if not (left - 1e-8 <= center[i] <= right + 1e-8 and left - 1e-8 <= center[j] <= right + 1e-8):
                continue
            # Require agreement within the MS1 confirmation tolerance, even for a wide ROI.
            tol = min(mz[i], mz[j]) * min(ppm, 3.) * 1e-6
            if abs(mz[i] - mz[j]) <= tol:
                pairs.append((i, j, max(mz[i], mz[j]) - tol, min(mz[i], mz[j]) + tol))
    return [pair for pair in pairs if degree[pair[0]] == degree[pair[1]] == 1]


def _resolve(pair, trace, peakwidth):
    """Require a single shared local summit separated from the dominant edge signal by a valley."""
    if len(trace) < 5:
        return None
    start, end = pair.rt_min.to_numpy(), pair.rt_max.to_numpy()
    measured = pair.apex_rt_min.to_numpy()
    if not any(np.allclose(measured, edge, atol=1e-8, rtol=0) for edge in (start, end)):
        return None
    rt, mz, intensity = np.asarray([row[:3] for row in trace]).T
    if not np.all(np.diff(rt) > 0):
        return None
    centers = pair.xcms_rt_min.to_numpy()
    indexes = np.abs(rt[:, None] - centers).argmin(axis=0)
    # Both reported centers must be on the same half-height peak. Reject
    # shoulders with another resolved maximum or a gap between the two centers.
    summits, props = find_peaks(intensity, prominence=0.5 * intensity)
    if len(summits) != 1:
        return None
    top = summits[0]
    left, right = props["left_bases"][0], props["right_bases"][0]
    if not (start.max() <= rt[top] <= end.min() and left < indexes.min() and indexes.max() < right):
        return None
    half = intensity[top] / 2
    if np.min(intensity[min(top, indexes.min()):max(top, indexes.max())+1]) < half:
        return None
    if min(top - left, right - top) < 2 or not peakwidth[0] <= 60 * (rt[right] - rt[left]) <= peakwidth[1]:
        return None
    # A missing or competing centroid is not a measured valley.
    region = slice(left, right + 1)
    x, masses, y = rt[region], mz[region], intensity[region]
    if not np.isfinite(masses).all() or np.max(np.diff(x)) > 3 * np.median(np.diff(x)):
        return None
    shared = ((x >= start.max()) & (x <= end.min()) &
              (masses >= pair.mz_min.max() - 1e-10) & (masses <= pair.mz_max.min() + 1e-10))
    if shared.sum() < 3:
        return None
    # Count each MS1 survey once. Retain both original centWave records for inspection.
    return dict(xcms_peak_id="+".join(sorted(pair.xcms_peak_id.astype(str))),
                mz_min=masses.min(), mz_max=masses.max(), feature_mz=np.average(masses, weights=y),
                rt_min=x[0], rt_max=x[-1], peak_area=trapezoid(y, x * 60),
                apex_native_scan_id=trace[top][3], apex_mz=mz[top],
                apex_rt_min=rt[top], apex_intensity=intensity[top],
                xcms_rt_min=np.nan, xcms_peak_height=np.nan, snr=np.nan,
                quantitation_source="overlap_eic",
                original_xcms_peaks=pair.drop(columns=["source_file", "source_path", "polarity"],
                                              errors="ignore").to_json(orient="records", double_precision=15))


class OverlapReview:
    """Collect only candidate EICs in the existing single-file, single-polarity MS1 pass."""

    def __init__(self, peaks: pd.DataFrame, roi_ppm: float):
        self.pairs = _pairs(peaks, roi_ppm)
        self.traces = [[] for _ in self.pairs]
        starts, ends = peaks.rt_min.to_numpy(), peaks.rt_max.to_numpy()
        self.start = np.array([min(starts[i], starts[j]) for i, j, *_ in self.pairs])
        self.end = np.array([max(ends[i], ends[j]) for i, j, *_ in self.pairs])

    def observe(self, rt, masses, intensities, scan):
        for k in np.flatnonzero((self.start <= rt) & (rt <= self.end)):
            _, _, lo, hi = self.pairs[k]
            i = masses.searchsorted(lo)
            j = masses.searchsorted(hi, side="right")
            mass, height = (masses[i], intensities[i]) if j - i == 1 else (np.nan, 0.)
            self.traces[k].append((rt, mass, height, scan))

    def apply(self, peaks: pd.DataFrame, peakwidth) -> pd.DataFrame:
        resolved = []
        for (i, j, *_), trace in zip(self.pairs, self.traces):
            update = _resolve(peaks.iloc[[i, j]], trace, peakwidth)
            if update is not None:
                resolved.append((i, j, update))
        if not resolved:
            return peaks
        peaks["quantitation_source"] = "xcms"
        peaks["original_xcms_peaks"] = ""
        for i, _, update in resolved:
            for field, value in update.items():
                peaks.at[peaks.index[i], field] = value
        return peaks.drop(index=peaks.index[[j for _, j, _ in resolved]]).reset_index(drop=True)
