"""Flag plausible in-source fragments using paired MS1 chromatograms, not MS/MS scores."""
from __future__ import annotations

from bisect import bisect_left
from collections import defaultdict
from functools import lru_cache
import logging
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd

from .library_catalog import reported_library_name
from .camera import IsotopeScreen, isotope_charge


# Neutral residue masses in Da. Keys are the putative products, not the parents.
_HEX = 162.05282342  # C6H10O5
_SO3 = 79.95681503
_NEUAC = 291.09541651  # C11H17NO8
_HEXNAC = 203.07937252  # C8H13NO5
PARENTS = {
    'Cer': (('HexCer', 'Hex', _HEX), ('Hex2Cer', '2Hex', 2 * _HEX)),
    'HexCer': (('SHexCer', 'SO3', _SO3), ('Hex2Cer', 'Hex', _HEX),
               ('Hex3Cer', '2Hex', 2 * _HEX)),
    'Hex2Cer': (('Hex3Cer', 'Hex', _HEX), ('GM3', 'NeuAc', _NEUAC),
                ('Hex2HexNAcCer', 'HexNAc', _HEXNAC)),
    'Hex3Cer': (('Hex4Cer', 'Hex', _HEX), ('Gb4', 'HexNAc', _HEXNAC)),
    'Hex4Cer': (('Hex5Cer', 'Hex', _HEX),),
    'HexSPB': (('SHexSPB', 'SO3', _SO3),),
    'SPB': (('HexSPB', 'Hex', _HEX),),
    'GM3': (('GD3', 'NeuAc', _NEUAC), ('GM2', 'HexNAc', _HEXNAC)),
    'GM2': (('GD2', 'NeuAc', _NEUAC), ('GM1', 'Hex', _HEX)),
    'GM1': (('GD1', 'NeuAc', _NEUAC),),
    'GD1': (('GT1', 'NeuAc', _NEUAC),),
    'GT1': (('GQ1', 'NeuAc', _NEUAC),),
}
_SINGLE = {('+', '[M+H]+'), ('-', '[M-H]-')}
_DOUBLE = {('+', '[M+2H]2+'), ('-', '[M-2H]2-')}
_DOUBLE_PRODUCTS = {'GM3', 'GM2', 'GM1', 'GD1', 'GT1'}
SCREEN_VERSION = 2
HALF_WINDOW_MIN = .13
MAX_APEX_SECONDS = 2.
MIN_CORRELATION = .90
PARENT_COLUMN = 'Possible parent ion'


def _class(name):
    # The mass and explicit chains already include additional hydroxylation.
    return {'LacCer': 'Hex2Cer', 'SHexCer+O': 'SHexCer',
            'GD1a': 'GD1', 'GD1b': 'GD1', 'GT1b': 'GT1', 'GQ1b': 'GQ1'}.get(name, name)


def _chains(name):
    """Preserve LCB/acyl order. A sum composition cannot resolve an isomer."""
    if not isinstance(name, str) or '/' not in name:
        return None
    text = reported_library_name(name.strip())
    match = re.search(r'(?:\(|\s)([mdt]?\d+:\d+(?:;O[123]?)?)/(h?\d+:\d+(?:;O[123]?)?)\)?$', text)
    if not match:
        return None
    base, acyl = match.groups()
    if base[0] in 'mdt':
        base = base[1:] + ';O' + str('mdt'.index(base[0]) + 1)
    if acyl.startswith('h'):
        acyl = acyl[1:] + ';O'
    return base.replace(';O1', ';O'), acyl.replace(';O1', ';O')


def _compatible(known, chains, rt, expected, tolerance):
    """Veto a conflicting chain assignment at this peak, never require parent MS/MS."""
    if not known or not chains:
        return True
    span = (MAX_APEX_SECONDS + 1e-9) / 60
    first = bisect_left(known, (rt - span,))
    for idx in range(first, len(known)):
        time, mz, other = known[idx]
        if time > rt + span:
            break
        if abs(mz - expected) <= tolerance and other != chains:
            return False
    return True


def coelution(times, product, parent):
    """Compare unshifted traces over the same survey scans, without interpolating gaps."""
    t, x, y = (np.asarray(v, dtype=float) for v in (times, product, parent))
    if (len(t) < 7 or not (t.shape == x.shape == y.shape) or not np.isfinite([t, x, y]).all()
            or np.any(np.diff(t) <= 0) or x.min() < 0 or y.min() < 0):
        return None
    i, j = int(x.argmax()), int(y.argmax())
    dt = abs(t[i] - t[j]) * 60
    if dt > MAX_APEX_SECONDS + 1e-9 or min(i, j) < 2 or max(i, j) > len(t) - 3:
        return None
    # Require both flanks and enough shared signal. A common baseline or a
    # single coincident spike can otherwise yield a near-perfect correlation.
    for v, k in ((x, i), (y, j)):
        if v[k] <= 0 or max(v[:k].min(), v[k+1:].min()) > .8 * v[k]:
            return None
    # As in chromatographic feature grouping, don't reward shared baseline.
    shared = (x >= x[i] * .05) & (y >= y[j] * .05)
    if (shared.sum() < 5 or shared[:min(i, j)].sum() < 2 or shared[max(i, j)+1:].sum() < 2
            or not shared[i] or not shared[j]):
        return None
    a, b = x[shared] / x[i], y[shared] / y[j]
    if np.ptp(a) < .2 or np.ptp(b) < .2:
        return None
    r = float(np.corrcoef(a, b)[0, 1])
    return (r, dt) if r >= MIN_CORRELATION else None


def _signal(masses, intensity, center, width):
    lo, hi = masses.searchsorted(center - width), masses.searchsorted(center + width, side='right')
    total = float(intensity[lo:hi].sum())
    return total, float(masses[lo:hi] @ intensity[lo:hi]) / total if total else math.nan


def _near_ms2(times, signal, apex, rt):
    """Require the acquisition to be bracketed by signal from the same local peak."""
    after = times.searchsorted(rt, side='right')
    if after == 0 or after == len(times) or signal[apex] <= 0:
        return False
    if max(rt - times[after-1], times[after] - rt, abs(times[apex] - rt)) * 60 > MAX_APEX_SECONDS + 1e-9:
        return False
    support = signal[min(after-1, apex):max(after, apex)+1]
    return support.min() >= .20 * signal[apex]


def check_peak(scans, subclass, theory, apex_rt, ppm, da, *, unlinked=False,
               charge=1, chains=None, known=None):
    """List candidate parent classes and measured m/z values for one local peak."""
    def width(mz):
        # A broad survey-search window must not span two neutral-loss hypotheses.
        return min(da if da is not None else mz * ppm * 1e-6, mz * 10e-6)

    if (subclass not in PARENTS or charge not in (1, 2)
            or (charge == 2 and subclass not in _DOUBLE_PRODUCTS)
            or len(scans) < 7 or not math.isfinite(theory) or theory <= 0):
        return ''
    times = np.array([s[0] for s in scans])

    def extract(center):
        return np.array([_signal(m, v, center, width(center)) for _, m, v in scans]).T

    x, child_mz = extract(theory)
    i = x.argmax()
    if unlinked:
        if not _near_ms2(times, x, i, apex_rt):
            return ''
    elif not math.isclose(times[i], apex_rt, abs_tol=1e-7, rel_tol=0):
        return ''
    evidence = []
    for parent, _, delta in PARENTS[subclass]:
        step = delta / charge
        expected = theory + step
        y, parent_mz = extract(expected)
        j = y.argmax()
        if not y[j] or not x[i] or abs(parent_mz[j] - child_mz[i] - step) > width(expected):
            continue
        hit = coelution(times, x, y)
        if hit is not None and _compatible(known and known.get(parent), chains, times[j], expected, width(expected)):
            evidence.append(f'{parent} {parent_mz[j]:.4f}')
    return ' / '.join(evidence)


def _read_windows(reader, queries, ppm, da, assignments, camera):
    """Read nearby scans once per file, even when multiple spectra share the same peak."""
    from .targeted_mzml_pipeline import _extract_scan_rt

    ids = list(reader.default_index)
    positions = {v: i for i, v in enumerate(ids)}

    @lru_cache(maxsize=128)
    def read(index):
        scan = reader.get_by_id(ids[index])
        rt = _extract_scan_rt(scan)
        if rt is None or not math.isfinite(rt):
            return None
        mode = '+' if 'positive scan' in scan else '-' if 'negative scan' in scan else ''
        if not mode or ('negative scan' in scan and 'positive scan' in scan):
            return None
        if scan.get('ms level') == 2:
            return mode, rt, None, None
        if scan.get('ms level') != 1:
            return None

        def array(key):
            raw = scan.get(key, [])
            return np.asarray(raw.decode() if hasattr(raw, 'decode') else raw, dtype=float)

        mz, values = array('m/z array'), array('intensity array')
        keep = np.isfinite(mz) & np.isfinite(values) & (values > 0)
        mz, values = mz[keep], values[keep]
        if np.any(mz[1:] < mz[:-1]):
            order = np.argsort(mz)
            mz, values = mz[order], values[order]
        return mode, rt, mz, values

    def surveys(pos, direction, mode, center):
        stop = -1 if direction < 0 else len(ids)
        for index in range(pos + direction, stop, direction):
            scan = read(index)
            if scan is None or scan[0] != mode:
                continue
            if abs(scan[1] - center) > HALF_WINDOW_MIN + 1e-9:
                break
            if scan[2] is not None:
                yield scan[1:]

    notes = {}
    for (anchor, mode, adduct, center, unlinked, charge, isf_query, mass), indices in sorted(
            queries.items(), key=lambda item: positions.get(item[0][0], -1)):
        pos = positions.get(anchor)
        if pos is None:
            continue
        peak = read(pos)
        if peak is None or peak[0] != mode or abs(peak[1] - center) > 1e-7:
            continue
        if (peak[2] is None) != unlinked:
            continue
        before = surveys(pos, -1, mode, center)
        survey = next(before, None) if unlinked else peak[1:]
        if survey is None:
            continue
        if mass is not None:
            camera.add_scan(survey, mass, charge, mode, indices)
        if isf_query is not None:
            scans = [survey, *before, *surveys(pos, 1, mode, center)]
            scans.sort(key=lambda s: s[0])
            cls, theory, chains = isf_query
            note = check_peak(scans, cls, theory, center, ppm, da, unlinked=unlinked,
                              charge=charge, chains=chains, known=assignments[adduct])
            if note:
                notes.update(dict.fromkeys(indices, note))
    return notes


def screen_file(rows, path: Path, ppm, da, *, isf=True, camera=None, fallback=None):
    """Share one indexed MS1 pass per injection. Both outputs are advisory."""
    from pyteomics import mzml

    queries = {}
    if rows.empty or not {'observed_mz', 'polarity', 'adduct', 'source_path'} <= set(rows):
        return fallback or {}
    if rows.source_path.nunique(dropna=False) != 1:
        raise ValueError('Screen one injection at a time.')
    assignments = defaultdict(lambda: defaultdict(list))
    for row in rows.itertuples():
        if pd.isna(row.polarity) or pd.isna(row.adduct):
            continue
        charge = isotope_charge(row.adduct, row.polarity)
        if charge is None:
            continue
        peak_id = getattr(row, 'xcms_peak_id', None)
        unlinked = pd.isna(peak_id) or not str(peak_id).strip()
        center = getattr(row, 'observed_rt' if unlinked else 'apex_rt_min', None)
        anchor = getattr(row, 'native_scan_id' if unlinked else 'apex_native_scan_id', None)
        if not all(pd.notna(v) and pd.api.types.is_number(v) and math.isfinite(v)
                   for v in (row.observed_mz, center)) or center < 0 or row.observed_mz <= 0:
            continue
        isf_query = None
        ion = (row.polarity, row.adduct)
        if isf and (ion in _SINGLE or ion in _DOUBLE):
            cls = _class(getattr(row, 'compound_class', None))
            chains = _chains(getattr(row, 'lipid_name', None))
            rank = getattr(row, 'rank', 1)
            if chains and pd.notna(rank) and rank == 1:
                assignments[row.adduct][cls].append((center, row.observed_mz, chains))
            error = getattr(row, 'ppm_error', None)
            if (cls in PARENTS and (charge == 1 or cls in _DOUBLE_PRODUCTS)
                    and pd.notna(error) and pd.api.types.is_number(error)
                    and math.isfinite(error) and error > -1e6):
                theory = row.observed_mz / (1 + error * 1e-6)
                isf_query = (cls, round(theory, 7), chains)
        use_survey = camera is not None and row.Index not in camera.linked
        if pd.isna(anchor) or not str(anchor).strip() or (isf_query is None and not use_survey):
            continue
        # The observed MS1 centroid, not the library m/z, anchors the isotope test.
        apex_mz = getattr(row, 'apex_mz', None)
        measured = row.observed_mz
        if (not unlinked and pd.notna(apex_mz) and pd.api.types.is_number(apex_mz)
                and math.isfinite(apex_mz) and apex_mz > 0):
            measured = apex_mz
        key = (str(anchor), *ion, center, unlinked, charge, isf_query, measured if use_survey else None)
        queries.setdefault(key, []).append(row.Index)
    if not queries:
        return fallback or {}
    for classes in assignments.values():
        for peaks in classes.values():
            peaks.sort()
    try:
        with mzml.MzML(str(path), use_index=True, decode_binary=False) as reader:
            return _read_windows(reader, queries, ppm, da, assignments, camera)
    except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
        logging.getLogger(__name__).warning('MS1 coelution check unavailable for %s: %s', path.name, exc)
        return fallback or {}


def annotate_ms1(matches, config, logger, *, features=None, isf=True):
    """Flag original acquisitions before selecting representative spectra."""
    parents = {}
    camera = IsotopeScreen()
    camera.add_features(matches, features)
    for path, sample in matches.groupby('source_path', sort=False):
        parents.update(screen_file(sample, Path(path), config.precursor_ppm, config.precursor_da,
                                   isf=isf, camera=camera))
    if isf:
        matches['possible_isf'] = matches.index.map(parents).fillna('')
        logger.info('Flagged %d possible in-source fragment annotations', len(parents))
    isotopes = camera.run(getattr(config, 'rscript_path', None))
    if isotopes:
        matches['possible_isotope'] = matches.index.map(isotopes).fillna('')
    logger.info('Flagged %d possible isotope annotations', len(isotopes))
    return camera.status
