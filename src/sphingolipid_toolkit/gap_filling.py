"""Conservative MS1 gap filling for merged centWave reports only."""
from __future__ import annotations

import json
import logging
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from importlib.resources import files

import numpy as np
import pandas as pd

from .feature_alignment import RT_SPAN

MIN_MZ_WIDTH_PPM = 10.
REQUIRED = ('rt_min', 'rt_max', 'mz_min', 'mz_max', 'apex_intensity')
_LOG = logging.getLogger(__name__)


def _candidates(review, report, trace):
    """A measured, unique group is required. Never use an inferred or MS2-only peak as an anchor."""
    source, alignment = review.source, review.alignment
    peaks = alignment.features
    if not set(REQUIRED).issubset(peaks):
        return []
    keys = ['sample_id', 'polarity', 'xcms_peak_id']
    assigned = trace.assign(resolution_level=review.rows.resolution_level)
    attached = assigned.join(peaks.set_index(keys).group_id, on=keys).dropna(subset=['group_id'])
    identities = ['group_id', 'lipid_name', 'adduct', 'polarity', 'resolution_level']
    conflicts = attached.drop_duplicates(identities).groupby('group_id').size()
    attached['report'] = attached.report_id.fillna(attached.merged_into)
    links = attached.dropna(subset=['report'])[['group_id', 'report']].drop_duplicates()
    links = links.loc[~links.group_id.duplicated(keep=False) & ~links.report.duplicated(keep=False)]
    links = links.loc[links.group_id.isin(conflicts.index[conflicts.eq(1)])]
    headers = source.samples.set_index('sample_id').area_column
    positions = dict(zip(report.report_id, report.index))
    refs = peaks.loc[peaks.group_id.isin(links.group_id)].groupby('group_id')
    channels = {key: frame.sort_values('mz') for key, frame in peaks.groupby(['sample_id', 'polarity'])}
    proposals = []
    for group_id, rid in links.itertuples(index=False, name=None):
        group = refs.get_group(group_id)
        if group.cohort.nunique() != 1 or group.sample_id.duplicated().any():
            continue
        mode, cohort = group.polarity.iloc[0], group.cohort.iloc[0]
        values = group[[*REQUIRED, 'peak_area']].apply(pd.to_numeric, errors='coerce')
        if (not np.isfinite(values.to_numpy()).all() or values.peak_area.le(0).any()
                or values.apex_intensity.le(0).any() or values.mz_min.le(0).any()
                or (values.mz_min > values.mz_max).any() or (values.rt_min >= values.rt_max).any()
                or not group.apex_rt_min.between(values.rt_min - 1e-9, values.rt_max + 1e-9).all()):
            continue
        row = positions[rid]
        targets = alignment.offsets.loc[alignment.offsets.cohort.eq(cohort) & alignment.offsets.polarity.eq(mode)]
        present = set(group.sample_id)
        targets = [sid for sid in targets.sample_id if sid not in present
                   and pd.isna(report.at[row, headers[sid]])]
        if not targets:
            continue
        for sid in targets:
            local = channels.get((sid, mode))
            if local is None:
                continue
            # A detected but ambiguous local peak is not a missing observation.
            mass = local.mz.to_numpy()
            width = source.precursor_da or group.mz.max() * source.precursor_ppm * 1e-6
            lo = mass.searchsorted(group.mz.min() - width - 1e-12)
            hi = mass.searchsorted(group.mz.max() + width + 1e-12, 'right')
            if any(((abs(mass[lo:hi] - ref.mz) <= width + 1e-12)
                    & (abs(local.time.to_numpy()[lo:hi] - ref.time) <= RT_SPAN + 1e-12)).any()
                   for ref in group.itertuples()):
                continue
            proposals.append(dict(row=int(row), target=sid, group=int(group_id), mode=mode, cohort=cohort))
    return proposals


def _local_inputs(source, *, sizes=None):
    paths = {}
    for sample, size in zip(source.samples.itertuples(), source.xcms_inputs if sizes is None else sizes):
        name = str(sample.source_file)
        if Path(name).name != name or Path(name).suffix.lower() != '.mzml':
            continue
        for path in (Path(sample.source_path), source.path.parent / name):
            if not path.is_absolute() or path.name != name or str(path).startswith(('\\\\', '//')):
                continue
            if path.is_file() and path.stat().st_size == size:
                paths[sample.sample_id] = path.resolve()
                break
    if len(set(paths.values())) != len(paths):
        raise ValueError('Two samples refer to the same raw file.')
    return paths


def _integrate(review, proposals, paths):
    from .untargeted import find_rscript

    alignment = review.alignment
    anchors = alignment.features
    anchors = anchors.loc[anchors.group_id.isin({p['group'] for p in proposals})]
    ids = sorted(set(anchors.sample_id) | {p['target'] for p in proposals})
    mode = proposals[0]['mode']
    shifts = alignment.offsets.loc[alignment.offsets.polarity.eq(mode)].set_index('sample_id').shift_min
    config = dict(paths=[str(paths[s]) for s in ids], ids=ids, mode=mode, ppm=MIN_MZ_WIDTH_PPM,
                  shift_seconds=[float(shifts[s])*60 for s in ids])
    frames = anchors[['group_id', 'sample_id', 'mz', 'mz_min', 'mz_max', 'apex_rt_min',
                      'rt_min', 'rt_max', 'peak_area', 'apex_intensity']].copy()
    # XCMS 4.8 can drop the matrix dimension on a one-row peak table.
    # Carry a real, unrelated peak as context, excluded from feature definitions.
    if len(frames) == 1:
        context = alignment.features
        context = context.loc[context.sample_id.isin(ids) & context.polarity.eq(mode)
                              & ~context.group_id.isin(frames.group_id), frames.columns].dropna()
        if context.empty:
            return []
        frames = pd.concat([frames, context.iloc[:1].assign(group_id=-1)])
    script = files('sphingolipid_toolkit').joinpath('r', 'xcms_gap_fill.R')
    with TemporaryDirectory(prefix='.gap_') as directory:
        work = Path(directory)
        frames.to_csv(work/'peaks.csv', index=False)
        pd.DataFrame(proposals)[['group','target']].to_csv(work/'requests.csv', index=False)
        proc = subprocess.run([str(find_rscript(None)), '--vanilla', str(script)], cwd=work,
                              env=dict(os.environ, TMPDIR='.', TMP='.', TEMP='.'),
                              input=json.dumps(config, ensure_ascii=True), text=True, encoding='utf8',
                              errors='replace', stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              creationflags=subprocess.CREATE_NO_WINDOW if os.name == 'nt' else 0)
        if proc.returncode:
            raise RuntimeError(proc.stdout[-1500:])
        return pd.read_csv(work/'areas.csv').to_dict('records')


def fill_missing_areas(review, report, trace, notify=None):
    """Return only validated report cell updates. Raw features and identifications stay immutable."""
    source = review.source
    if not (review.merge_repeats and review.alignment is not None and source.xcms_inputs):
        return {}
    requests = _candidates(review, report, trace)
    if not requests:
        return {}
    updates = {}
    headers = source.samples.set_index('sample_id').area_column
    paths = _local_inputs(source)
    skipped = 0
    for _, group in pd.DataFrame(requests).groupby(['mode', 'cohort']):
        anchors = review.alignment.features
        needed = set(anchors.loc[anchors.group_id.isin(group.group), 'sample_id']) | set(group.target)
        if not needed.issubset(paths):
            skipped += len(group)
            _LOG.warning('Gap filling skipped because original mzML files are missing or have changed.')
            continue
        pending = {(p['group'], p['target']):p for p in group.to_dict('records')}
        try:
            values = _integrate(review, list(pending.values()), paths)
        except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
            skipped += len(group)
            _LOG.warning('XCMS gap filling unavailable. Missing areas remain blank. %s', exc)
            continue
        for result in values:
            request = pending.pop((result['group'], result['target']))
            area = float(result['area'])
            if math.isfinite(area) and area > 0:
                updates[request['row'], headers[request['target']]] = area
    if notify is not None:
        notify(f'Gap filling added {len(updates)} MS1 areas.')
        if skipped:
            notify(f'{skipped} areas could not be checked. Verify the original mzML files and XCMS installation.')
    return updates
