"""Conservative cross-injection alignment from measured MS1 features in a result workbook."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .result_writer import SCAN_ID_DTYPES, workbook_stamp


RT_SPAN = 0.20
MAX_SHIFT = 1.0
MIN_ANCHORS = 3
ANCHOR_RESIDUAL = 0.10


@dataclass
class Alignment:
    offsets: pd.DataFrame
    features: pd.DataFrame
    matrix: pd.DataFrame


def _measurements(source):
    # A target list's nominal m/z and RT are not measured peaks.
    if workbook_stamp(source.path) != source.stamp:
        raise ValueError('The results changed. Reopen the workbook.')
    required = {'source_path', 'polarity', 'xcms_peak_id', 'apex_rt_min', 'peak_area'}
    with pd.ExcelFile(source.path, engine='openpyxl') as book:
        if 'features' not in book.sheet_names:
            return pd.DataFrame()
        columns = required | {'feature_mz', 'apex_mz', 'feature_source', 'quantitation_source'}
        if source.xcms_inputs:
            columns.update(('rt_min', 'rt_max', 'mz_min', 'mz_max', 'apex_intensity'))
        peaks = pd.read_excel(book, 'features', usecols=lambda key: key in columns,
                              dtype=SCAN_ID_DTYPES, keep_default_na=False, na_values=[''])
    if workbook_stamp(source.path) != source.stamp:
        raise ValueError('The results changed. Reopen the workbook.')
    if peaks.empty or not required.issubset(peaks):
        return pd.DataFrame()
    peaks['sample_id'] = peaks.source_path.map(source.samples.set_index('source_path').sample_id)
    peaks['mz'] = peaks.get('feature_mz', peaks.get('apex_mz', np.nan))
    if 'feature_source' in peaks:
        target = peaks.feature_source.eq('target_list')
        peaks.loc[target, 'mz'] = peaks.get('apex_mz', np.nan)
    if 'quantitation_source' in peaks:
        peaks = peaks.loc[~peaks.quantitation_source.eq('target_list')].copy()
    for key in ('mz', 'apex_rt_min', 'peak_area'):
        peaks[key] = pd.to_numeric(peaks[key], errors='raise')
    area = peaks.peak_area.dropna()
    if not np.isfinite(area).all() or area.lt(0).any():
        raise ValueError('Invalid integrated area in features.')
    peaks = peaks.loc[peaks.mz.gt(0) & np.isfinite(peaks.mz) & peaks.apex_rt_min.ge(0)
                      & np.isfinite(peaks.apex_rt_min)].copy()
    keys = ['sample_id', 'polarity', 'xcms_peak_id']
    if peaks[keys].isna().any().any() or peaks.duplicated(keys).any():
        raise ValueError('Missing or duplicate sample, polarity or peak ID in features.')
    return peaks.sort_values('mz', kind='stable').reset_index(drop=True)


def _pairs(left, right, ppm, da, window):
    """Reciprocal unique neighbours in m/z and time, never nearest of ambiguous peaks."""
    a, b = left.mz.to_numpy(), right.mz.to_numpy()
    t, u = left.time.to_numpy(), right.time.to_numpy()
    tol = da if da is not None else a * ppm * 1e-6
    lo = b.searchsorted(a - tol - 1e-12)
    hi = b.searchsorted(a + tol + 1e-12, side='right')
    # Count even ambiguous links for the reverse uniqueness check. Store at
    # most one proposal per left feature, even for dense mass windows.
    incoming = np.zeros(len(b), dtype=np.int64)
    candidate = np.full(len(a), -1, dtype=np.int64)
    for i in np.flatnonzero(hi > lo):
        l, h = lo[i], hi[i]
        limit = da if da is not None else np.minimum(a[i], b[l:h]) * ppm * 1e-6
        good = (np.abs(a[i] - b[l:h]) <= limit + 1e-12) & (np.abs(t[i] - u[l:h]) <= window + 1e-12)
        matches = np.flatnonzero(good) + l
        incoming[matches] += 1
        if len(matches) == 1:
            candidate[i] = matches[0]
    i = np.flatnonzero(candidate >= 0)
    unique = i[incoming[candidate[i]] == 1]
    return left.index.to_numpy()[unique], right.index.to_numpy()[candidate[unique]]


def _estimate(reference, other, source):
    i, j = _pairs(reference, other, source.precursor_ppm, source.precursor_da, MAX_SHIFT)
    if not len(i):
        return None, 0
    delta = other.loc[j, 'time'].to_numpy() - reference.loc[i, 'time'].to_numpy()
    # Multiple elution peaks of one mass cannot establish a shift by themselves.
    mass = reference.loc[i, 'mz'].to_numpy()
    gap = source.precursor_da if source.precursor_da is not None else mass[:-1] * source.precursor_ppm * 1e-6
    bins = np.cumsum(np.r_[True, np.diff(mass) > gap])
    shifts = pd.Series(delta).groupby(bins).median().to_numpy()
    keep = np.abs(shifts - np.median(shifts)) <= ANCHOR_RESIDUAL + 1e-12
    n = int(keep.sum())
    if n < MIN_ANCHORS or n * 2 <= len(shifts):
        return None, n
    return float(np.median(shifts[keep])), n


def _feature_groups(peaks, source):
    """Grow groups only when the new peak uniquely matches every member."""
    peaks['group_id'] = peaks.index.to_numpy()
    for _, block in peaks.groupby('polarity', sort=False):
        samples = [frame for _, frame in block.groupby('sample_id', sort=False)]
        previous = []
        members = {}
        for current in samples:
            proposals = {}
            for earlier in previous:
                # With too few anchors for fitting, allow only direct measured
                # time matches. Never use another cohort's correction.
                same_scale = earlier.cohort.iat[0] == current.cohort.iat[0]
                a = earlier if same_scale else earlier.assign(time=earlier.apex_rt_min)
                b = current if same_scale else current.assign(time=current.apex_rt_min)
                left, right = _pairs(a, b, source.precursor_ppm, source.precursor_da, RT_SPAN)
                for i, j in zip(left, right):
                    proposals.setdefault(j, []).append(i)
            for j in current.index:
                matches = proposals.get(j, [])
                if matches and set(matches) == members[matches[0]]:
                    group = members[matches[0]]
                    group.add(j)
                    members[j] = group
                    peaks.at[j, 'group_id'] = peaks.at[matches[0], 'group_id']
                else:
                    members[j] = {j}
            previous.append(current)


def _matrix(peaks, rows, samples):
    """One row per MS1 group. MS/MS evidence is never transferred to another injection."""
    keys = ['sample_id', 'polarity', 'xcms_peak_id']
    linked = rows.loc[rows.xcms_peak_id.notna(), keys + ['lipid_name', 'adduct']].copy()
    linked['assignment'] = linked.lipid_name + ' ' + linked.adduct
    names = linked.groupby(keys, sort=False).assignment.agg(lambda values: '; '.join(dict.fromkeys(values)))
    grid = peaks.join(names, on=keys)
    grid['assignment'] = grid.assignment.fillna('MS1 only')
    base = grid.drop_duplicates('group_id').set_index('group_id')[['polarity']].rename(columns={'polarity': 'Polarity'})
    cols = [base]
    for sample in samples.itertuples():
        frame = grid.loc[grid.sample_id.eq(sample.sample_id)].set_index('group_id')
        part = frame[['mz', 'apex_rt_min', 'peak_area', 'assignment']].copy()
        part.columns = [f'{sample.sample_id} {field}' for field in ('m/z', 'RT (min)', 'Area', 'MS/MS')]
        cols.append(part)
    return pd.concat(cols, axis=1).reset_index(drop=True)


def align_features(source):
    peaks = _measurements(source)
    if peaks.empty:
        return None
    peaks['time'] = peaks.apex_rt_min.astype(float)
    peaks['cohort'] = peaks.sample_id
    offsets = []
    for polarity, channel in peaks.groupby('polarity', sort=False):
        groups = dict(tuple(channel.groupby('sample_id', sort=True)))
        ref = max(groups, key=lambda sample: len(groups[sample]))
        for sample, frame in groups.items():
            shift, anchors = (0., 0) if sample == ref else _estimate(groups[ref], frame, source)
            cohort = ref if shift is not None else sample
            status = 'Reference' if sample == ref else 'Aligned' if shift is not None else 'Separate'
            offsets.append((sample, polarity, cohort, shift or 0., anchors, status))
            peaks.loc[frame.index, 'time'] -= shift or 0.
            peaks.loc[frame.index, 'cohort'] = cohort
    info = pd.DataFrame(offsets, columns=['sample_id', 'polarity', 'cohort', 'shift_min', 'anchors', 'status'])
    _feature_groups(peaks, source)
    return Alignment(info, peaks, _matrix(peaks, source.annotations, source.samples))
