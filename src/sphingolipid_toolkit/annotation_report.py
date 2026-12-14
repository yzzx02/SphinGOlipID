"""Post-identification ECN assessment and measured sample-area export."""
from __future__ import annotations

from dataclasses import dataclass, replace
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd

from .annotation_table import REPORT_FIT_FIELDS, SPECTRAL_FIELDS, identification_table
from .feature_alignment import Alignment, RT_SPAN, align_features
from .library_catalog import normalize_result_names, reported_library_name
from .result_writer import SCAN_ID_DTYPES, workbook_stamp, write_annotation_table
from .rt_iup import RTIUPConfig, fit_ecn, predict_values
from .camera import IsotopeScreen, PEAK_FIELDS
from .source_fragments import SCREEN_VERSION, screen_file


AREA_RT_SPAN_MIN = RT_SPAN
DEFAULT_ECN_WINDOW_MIN = RTIUPConfig().rt_window_min
SHORT_SERIES_IUP_TOLERANCE_MIN = 0.10
ANNOTATION_FIELDS = ('source_path', 'polarity', 'xcms_peak_id', 'lipid_name', 'adduct',
                     'observed_mz', 'apex_rt_min', 'peak_area')
OPTIONAL_FIELDS = ('rank', 'total_score', 'resolution_level', 'native_scan_id', 'feature_source', 'observed_rt',
                   'matched_fragment_count', 'association_status', 'quantitation_source',
                   'apex_native_scan_id', 'apex_mz', 'possible_isf', 'possible_isotope')
SPECTRUM_FIELDS = ('source_path', 'polarity', 'native_scan_id', 'lipid_name', 'adduct',
                   'observed_mz', 'observed_rt', 'rank', 'total_score')
IDENTITY = ['lipid_name', 'adduct', 'polarity', 'resolution_level']
MODEL_FIELDS = ('model_id', 'sample_id', 'polarity', 'adduct', 'ecn_family', 'acyl_double_bonds',
                'fit_type', 'coefficients', 'r_squared', 'fit_carbon_min', 'fit_carbon_max', 'fit_inliers',
                'fit_strategy', 'final_inlier_count')
SOURCE_FIELDS = ('report_id', 'annotation_excel_row', 'sample_id', 'source_path', 'polarity', 'xcms_peak_id',
                 'native_scan_id', 'lipid_name', 'adduct', 'observed_mz', 'apex_rt_min', 'peak_area',
                 'rank', 'total_score', 'ecn_status', 'included')
_NAME = re.compile(r'([^()]+?)\s*(?:\(([^()]+)\)|\s+([^()]+))')
_BASE = re.compile(r'([mdt]?)(\d{1,3}):(\d{1,2})(;O[123]?)?')
_ACYL = re.compile(r'(h?)(\d{1,3}):(\d{1,2})(;O[123]?)?')
_BASIS = {'m': 1, 'd': 2, 't': 3}
_SINGLE_BASE = {'SPB', 'S1P', 'HexSPB', 'Hex3SPB', 'SHexSPB', 'LSM', 'Lyso-SM', 'LysoSM'}
RT_PASSED = ('within_window', 'iup_verified')
RT_FAILED = ('outside_window', 'iup_failed')
STATUS_NAMES = {'not_run': 'Not reviewed', 'unmodeled': 'Unmodeled', 'iup_failed': 'IUP Failed',
                'iup_verified': 'IUP Verified', 'within_window': 'ECN Verified', 'outside_window': 'Outside window'}
_STATUS_ORDER = {'ECN Verified': 0, 'IUP Verified': 0, 'Outside window': 1, 'IUP Failed': 1, 'Unmodeled': 2, 'Not reviewed': 3}


@dataclass(frozen=True)
class AnnotationSource:
    path: Path
    stamp: tuple[int, int, int]
    annotations: pd.DataFrame
    samples: pd.DataFrame
    precursor_ppm: float | None
    precursor_da: float | None = None
    sheet: str = 'annotations'
    library_revision: str | None = None
    xcms_inputs: tuple[int, ...] = ()

    @property
    def by_spectrum(self) -> bool:
        return self.sheet == 'spectrum_matches'


@dataclass(frozen=True)
class ECNReview:
    source: AnnotationSource
    rows: pd.DataFrame
    models: pd.DataFrame
    rt_window_min: float | None = None
    alignment: Alignment | None = None
    merge_repeats: bool = False
    exclude_isf: bool = False


def load_annotation_source(path: Path, *, sheet: str = 'annotations') -> AnnotationSource:
    if sheet not in ('annotations', 'spectrum_matches'):
        raise ValueError('Choose annotations or spectrum_matches as the RT source.')
    by_spectrum = sheet == 'spectrum_matches'
    path = path.resolve()
    stamp = workbook_stamp(path)
    with pd.ExcelFile(path, engine='openpyxl') as workbook:
        if not {sheet, 'input_files'} <= set(workbook.sheet_names):
            raise ValueError(f'Open a results workbook containing {sheet} and input_files.')
        options = dict(keep_default_na=False, na_values=[''])
        annotations = pd.read_excel(workbook, sheet_name=sheet, dtype=SCAN_ID_DTYPES, **options)
        samples = pd.read_excel(workbook, sheet_name='input_files', usecols=lambda col: col in ('source_file', 'source_path', 'size_bytes'), **options)
        settings = pd.read_excel(workbook, sheet_name='parameters', **options) if 'parameters' in workbook.sheet_names else None
        features = None
        params = {} if settings is None else settings.set_index('parameter').value
        need_isotopes = ('possible_isotope' not in annotations and
                         ('isotope_screen' not in params or str(params['isotope_screen']).startswith('Unavailable')))
        if (need_isotopes and not annotations.empty and 'features' in workbook.sheet_names
                and str(params.get('feature_detection', '')).startswith('XCMS centWave')):
            features = pd.read_excel(workbook, sheet_name='features', dtype=SCAN_ID_DTYPES,
                                     usecols=lambda col: col in PEAK_FIELDS, **options)
    if workbook_stamp(path) != stamp:
        raise ValueError('The source workbook changed. Reopen it to continue.')
    targeted = params.get('feature_detection') == 'target_list (no XCMS)'
    if targeted and 'peak_area' not in annotations:
        annotations['peak_area'] = np.nan
    missing = set(SPECTRUM_FIELDS if by_spectrum else ANNOTATION_FIELDS) - set(annotations)
    if missing and not annotations.empty:
        raise ValueError('Missing annotation fields: ' + ', '.join(sorted(missing)))
    sizes = samples.pop('size_bytes') if 'size_bytes' in samples else None
    if samples.empty or samples.isna().any().any() or samples.source_path.duplicated().any():
        raise ValueError('Sample files in input_files are missing or duplicated.')

    # Preserve the workbook's sample and annotation order, including samples
    # with no annotations and measurements with a genuine area of zero.
    samples.insert(0, 'sample_id', [f'S{i:02d}' for i in range(1, len(samples) + 1)])
    samples['area_column'] = samples.sample_id + ' | ' + samples.source_file.astype(str)
    fields = ANNOTATION_FIELDS + OPTIONAL_FIELDS + SPECTRAL_FIELDS
    annotations = normalize_result_names(annotations.loc[:, annotations.columns.isin(fields)].copy())
    stored_flags = 'possible_isf' in annotations
    annotations = annotations.reindex(columns=fields)
    for key in ('possible_isf', 'possible_isotope'):
        annotations[key] = annotations[key].astype('string').str.strip().replace('', pd.NA)
    annotations.insert(0, 'annotation_excel_row', np.arange(len(annotations)) + 2)
    annotations['sample_id'] = annotations.source_path.map(samples.set_index('source_path').sample_id)
    identifier = 'native_scan_id' if by_spectrum else 'xcms_peak_id'
    keys = ['sample_id', identifier, 'polarity', 'lipid_name', 'adduct']
    if annotations[keys].isna().any().any():
        raise ValueError(f'An annotation lacks the sample, {identifier}, polarity, lipid name or adduct.')
    try:
        annotations['peak_area'] = pd.to_numeric(annotations.peak_area, errors='raise')
    except (ValueError, TypeError) as exc:
        raise ValueError('Integrated peak areas must be numeric or blank.') from exc
    for column in ('observed_mz', 'apex_rt_min', 'rank', 'total_score'):
        annotations[column] = pd.to_numeric(annotations[column], errors='coerce')
    areas = annotations.peak_area.dropna()
    if not np.isfinite(areas).all() or areas.lt(0).any():
        raise ValueError('Integrated peak areas must be finite and nonnegative.')
    for column in ('observed_mz', 'apex_rt_min', 'rank', 'total_score'):
        annotations[column] = annotations[column].where(np.isfinite(annotations[column]))
    observed = pd.to_numeric(annotations.observed_rt, errors='coerce')
    annotations['observed_rt'] = observed.where(np.isfinite(observed) & observed.ge(0))
    valid_rt = np.isfinite(observed) & observed.ge(0)
    if by_spectrum and not valid_rt.all():
        raise ValueError('MS/MS acquisition RT must be finite and nonnegative.')
    if by_spectrum:
        if annotations[['rank', 'total_score']].isna().any().any():
            raise ValueError('Spectrum ranks and scores must be finite numbers.')
        annotations['ecn_rt_min'] = observed
        annotations['ecn_rt_source'] = 'ms2_acquisition'
    else:
        apex = annotations.apex_rt_min
        fallback = annotations.feature_source.eq('target_list') & apex.isna() & valid_rt
        annotations['ecn_rt_min'] = apex.mask(fallback, observed)
        annotations['ecn_rt_source'] = np.where(apex.notna(), 'ms1_apex', '')
        annotations.loc[fallback, 'ecn_rt_source'] = 'ms2_acquisition'
    annotations['resolution_level'] = annotations.resolution_level.fillna('')
    ppm, da = params.get('precursor_ppm'), params.get('precursor_da')
    if pd.notna(ppm) and pd.notna(da):
        raise ValueError('Conflicting MS1 mass tolerances in the workbook.')
    value = float(da) if pd.notna(da) else float(ppm) if pd.notna(ppm) else 10.0
    if not math.isfinite(value) or value <= 0:
        raise ValueError('Invalid MS1 mass tolerance in the workbook.')
    input_sizes = ()
    if sizes is not None:
        sizes = pd.to_numeric(sizes, errors='coerce')
        if np.isfinite(sizes).all() and sizes.gt(0).all():
            input_sizes = tuple(int(size) for size in sizes)
    xcms_inputs = input_sizes if params.get('feature_detection') == 'XCMS centWave' else ()
    source = AnnotationSource(path, stamp, annotations, samples, None if pd.notna(da) else value,
                              value if pd.notna(da) else None, sheet, params.get('library_revision_json'),
                              xcms_inputs)
    screen_version = pd.to_numeric(params.get('isf_screen_version', 1), errors='coerce')
    previous_screen = 'isf_screen' in params and screen_version < SCREEN_VERSION
    has_scan = annotations.apex_native_scan_id.notna() | annotations.native_scan_id.notna()
    need_isf = bool(xcms_inputs) and (not stored_flags or previous_screen)
    camera = IsotopeScreen() if need_isotopes else None
    if camera is not None:
        camera.add_features(annotations, features)
    if input_sizes and (need_isf or need_isotopes) and has_scan.any():
        # Older workbooks can be reviewed without repeating peak detection.
        from .gap_filling import _local_inputs

        paths = _local_inputs(source, sizes=input_sizes)
        for sid, block in annotations.groupby('sample_id', sort=False):
            if sid in paths:
                # Replace stale flags after a successful rescreen, including chain conflicts.
                notes = screen_file(block, paths[sid], source.precursor_ppm, source.precursor_da,
                                    isf=need_isf, camera=camera, fallback=block.possible_isf.dropna().to_dict())
                if need_isf:
                    annotations.loc[block.index, 'possible_isf'] = pd.Series(notes, index=block.index, dtype='string')
    if camera is not None:
        annotations['possible_isotope'] = pd.Series(camera.run(), index=annotations.index, dtype='string')
    return source


def _ecn_coordinates(name: str) -> tuple[str | None, int | None, int | None]:
    """Use reported explicit chains, with separate acyl oxygen and LCB families."""
    text = re.sub(r';([123])O(?=[/)])', r';O\1', reported_library_name(name.strip()))
    # Treat the legacy SL hydroxyl tag as a separate family, without
    # assigning its position or changing the reported lipid name.
    sl_tag = '(OH)' if text.startswith('SL(') and text.endswith(')(OH)') else ''
    match = _NAME.fullmatch(text.removesuffix(sl_tag))
    if match:
        head, parenthesized, bare = match.groups()
        base, _, acyl = (parenthesized or bare).partition('/')
        lcb, fa = _BASE.fullmatch(base.strip()), _ACYL.fullmatch(acyl.strip())
        if lcb:
            lcb_kind, lc, ldb, oxygen = lcb.groups()
            hydroxyl = int(oxygen[2:] or '1') if oxygen else _BASIS.get(lcb_kind)
            if hydroxyl not in (1, 2, 3) or (lcb_kind and _BASIS[lcb_kind] != hydroxyl) or int(lc) < 1:
                return None, None, None
            kind = 'mdt'[hydroxyl - 1]
            if not acyl and '/' not in (parenthesized or bare) and head.strip() in _SINGLE_BASE:
                cls = 'LSM' if head.strip() in {'Lyso-SM', 'LysoSM'} else head.strip()
                return f'{cls}({kind}x:y)', int(lc), int(ldb)
        if lcb and fa:
            alpha, fc, fdb, extra_oxygen = fa.groups()
            if int(fc) > 0:
                suffix = extra_oxygen or ''
                return f'{head.strip()}({kind}{lc}:{ldb}/{alpha}x:y{suffix}){sl_tag}', int(fc), int(fdb)
    return None, None, None


def initial_review(source: AnnotationSource) -> ECNReview:
    rows = source.annotations.assign(ecn_status='not_run', ecn_family='', acyl_carbon=np.nan,
                                     acyl_double_bonds=np.nan, model_id=pd.NA, fit_input=False,
                                     predicted_rt_min=np.nan, delta_rt_min=np.nan, extrapolated=False,
                                     iup_reference='', rt_verified=False, rt_shift_min=0.)
    return ECNReview(source, rows, pd.DataFrame(columns=MODEL_FIELDS))


def _review_short_series(rows, group, curves, tolerance):
    for (family, db), series in group.groupby(['ecn_family', 'acyl_double_bonds'], sort=False):
        training = series['rank'].eq(1) & series.get('fit_input', True)
        bounds = series.loc[training].groupby('acyl_carbon').ecn_rt_min.agg(['min', 'max'])
        if bounds.empty or len(bounds) > 2:
            continue
        candidates = [c for c in curves if c['细类'] == family and c['不饱和度'] != db]
        if not candidates:
            continue
        inversion = len(bounds) == 2 and bounds['max'].iloc[1] < bounds['min'].iloc[0] - tolerance - 1e-12
        for idx, row in series.iterrows():
            x = row.acyl_carbon
            covered = [c for c in candidates if c['x最小'] <= x <= c['x最大']]
            if not covered:
                continue
            passed = not inversion
            evidence = []
            if inversion:
                evidence.append(f'Two-point inversion: C{bounds.index[0]:g} {bounds["min"].iloc[0]:.3f} > '
                                f'C{bounds.index[1]:g} {bounds["max"].iloc[1]:.3f} min (tolerance {tolerance:g} min)')
            for curve in sorted(covered, key=lambda c: c['不饱和度']):
                pred = predict_values(curve['拟合类型'], curve['参数'], x)
                other_db = curve['不饱和度']
                lower = other_db < db
                ok = row.ecn_rt_min <= pred + tolerance + 1e-12 if lower else row.ecn_rt_min >= pred - tolerance - 1e-12
                passed = passed and ok
                evidence.append(f"{family} DB={other_db:g}, C{x:g}: {pred:.3f} min "
                                f"({'lower' if lower else 'higher'} DB, {'pass' if ok else 'fail'})")
            rows.at[idx, 'iup_reference'] = '; '.join(evidence)
            rows.at[idx, 'ecn_status'] = 'iup_verified' if passed else 'iup_failed'


def _explicit_chains(rows):
    return (rows.lipid_name.astype(str).str.contains('/', regex=False)
            | rows.ecn_family.fillna('').astype(str).str.endswith(('(mx:y)', '(dx:y)', '(tx:y)')))


def _repeat_groups(rows, source, alignment):
    """Use local/aligned feature IDs first, then cluster orphan MS/MS hits by exact chain identity."""
    ids = pd.Series(np.arange(len(rows)), index=rows.index)
    explicit = _explicit_chains(rows)
    keys = ['sample_id', 'polarity', 'xcms_peak_id']
    aligned = {}
    if alignment is not None:
        aligned = alignment.features.set_index(keys).group_id.to_dict()
    for _, block in rows.loc[explicit].groupby(IDENTITY, sort=False):
        if len(block) < 2:
            continue
        linked, orphans = {}, []
        for row in block.itertuples():
            key = (row.sample_id, row.polarity, row.xcms_peak_id)
            if pd.notna(row.xcms_peak_id):
                token = aligned.get(key, key)
                linked.setdefault(token, []).append(row.Index)
            else:
                orphans.append(row.Index)
        for members in linked.values():
            ids.loc[members] = members[0]
        if not orphans:
            continue
        # Compare unlinked spectra across injections too. A bounded span prevents
        # A~B and B~C from accidentally merging distant A and C.
        rt = block.ecn_rt_min - block.rt_shift_min
        mz = block.observed_mz
        clusters = []
        for idx in rt.loc[orphans].sort_values(kind='stable').index:
            if not (np.isfinite(rt[idx]) and np.isfinite(mz[idx]) and mz[idx] > 0):
                continue
            if clusters:
                group = clusters[-1]
                lo, hi = min(min_mass, mz[idx]), max(max_mass, mz[idx])
                limit = source.precursor_da if source.precursor_da is not None else lo * source.precursor_ppm * 1e-6
                if rt[idx] - rt[group[0]] <= RT_SPAN + 1e-12 and hi - lo <= limit + 1e-12:
                    group.append(idx)
                    min_mass, max_mass = lo, hi
                    continue
            clusters.append([idx])
            min_mass = max_mass = mz[idx]
        for group in clusters:
            # The group can have an independently supported area. The original
            # acquisition remains unlinked and retains its own MS/MS evidence.
            candidates = []
            for token, members in linked.items():
                times = rt.loc[members + group]
                masses = mz.loc[members + group]
                if times.isna().any() or masses.isna().any():
                    continue
                limit = source.precursor_da if source.precursor_da is not None else masses.min() * source.precursor_ppm * 1e-6
                if times.max() - times.min() <= RT_SPAN + 1e-12 and masses.max() - masses.min() <= limit + 1e-12:
                    candidates.append(token)
            if len(candidates) == 1:
                members = linked[candidates[0]]
                ids.loc[group] = members[0]
                members.extend(group)
            else:
                ids.loc[group] = group[0]
    return ids


def _prepare_candidates(source, joint, merge_repeats):
    rows = initial_review(source).rows
    terms = ['ecn_family', 'acyl_carbon', 'acyl_double_bonds']
    coordinates = [_ecn_coordinates(str(name)) for name in rows.lipid_name]
    rows[terms] = pd.DataFrame(coordinates, columns=terms, index=rows.index)
    multi = len(source.samples) > 1
    alignment = align_features(source) if joint and multi else None
    rows['fit_sample'] = rows.sample_id
    if alignment is not None:
        info = alignment.offsets.set_index(['sample_id', 'polarity'])
        offsets = rows[['sample_id', 'polarity']].join(info, on=['sample_id', 'polarity'])
        rows['fit_sample'] = offsets.cohort.fillna(rows.sample_id)
        rows['rt_shift_min'] = offsets.shift_min.fillna(0.)
    merge = (source.by_spectrum or alignment is not None) and (merge_repeats is not False)
    rows['repeat_group'] = _repeat_groups(rows, source, alignment)
    return rows, alignment, merge


def assess_ecn(source: AnnotationSource, rt_window_min: float = DEFAULT_ECN_WINDOW_MIN, *,
               joint: bool = True, merge_repeats: bool | None = None, exclude_isf: bool = True) -> ECNReview:
    if not math.isfinite(rt_window_min) or rt_window_min <= 0:
        raise ValueError('The ECN RT window must be finite and positive.')
    rows, alignment, merge = _prepare_candidates(source, joint, merge_repeats)
    return _fit_candidates(source, rows, alignment, merge, rt_window_min, exclude_isf)


def refit_coelution(review: ECNReview, exclude_isf: bool) -> ECNReview:
    """Toggle the exclusion without rereading or realigning the feature table."""
    if review.rt_window_min is None:
        raise ValueError('Run ECN review first.')
    if workbook_stamp(review.source.path) != review.source.stamp:
        raise ValueError('The results changed. Reopen the workbook.')
    rows = initial_review(review.source).rows
    for column in ('ecn_family', 'acyl_carbon', 'acyl_double_bonds', 'rt_shift_min', 'fit_sample', 'repeat_group'):
        rows[column] = review.rows[column]
    return _fit_candidates(review.source, rows, review.alignment, review.merge_repeats,
                           review.rt_window_min, exclude_isf)


def _fit_candidates(source, rows, alignment, merge, rt_window_min, exclude_isf):
    rows['ecn_status'] = 'unmodeled'
    terms = ['ecn_family', 'acyl_carbon', 'acyl_double_bonds']
    qualified = rows.loc[rows.ecn_family.notna() & np.isfinite(rows.ecn_rt_min) & rows.ecn_rt_min.ge(0)].copy()
    # Only the fit uses the reference time axis. Observations and residuals stay in sample time.
    qualified['ecn_rt_min'] = qualified.ecn_rt_min - qualified.rt_shift_min
    config = replace(RTIUPConfig(), rt_window_min=rt_window_min)
    records = []
    # Keep distinct acquisitions, including those with no peak or a shared peak.
    identifier = 'native_scan_id' if source.by_spectrum else 'xcms_peak_id'
    for (sample, mode, adduct), group in qualified.groupby(['fit_sample', 'polarity', 'adduct'], sort=False):
        group = group.copy()
        training = group.loc[group['rank'].eq(1)]
        if exclude_isf:
            training = training.loc[training.possible_isf.isna()]
        if merge:
            training = _representative_order(training).drop_duplicates('repeat_group')
        training = training.drop_duplicates(['sample_id', identifier, *terms]).sort_index()
        if training.empty:
            continue
        rows.loc[training.index, 'fit_input'] = True
        group.loc[training.index, 'fit_input'] = True
        curves = fit_ecn(training.rename(columns={
            'ecn_family': '细类', 'acyl_carbon': 'x碳数', 'acyl_double_bonds': '曲线不饱和度',
            'ecn_rt_min': '归一化保留时间',
        }), config, keep_short_series=False).lines
        curves = curves.to_dict('records')
        for curve in curves:
            family, double_bonds = curve['细类'], int(curve['不饱和度'])
            hits = group.loc[group.ecn_family.eq(family) & group.acyl_double_bonds.eq(double_bonds)]
            predicted = predict_values(curve['拟合类型'], curve['参数'], hits.acyl_carbon.to_numpy(dtype=float))
            residual = hits.ecn_rt_min - predicted
            low, high = curve['x最小'], curve['x最大']
            model_id = len(records) + 1
            rows.loc[hits.index, 'model_id'] = model_id
            rows.loc[hits.index, 'predicted_rt_min'] = predicted + hits.rt_shift_min
            rows.loc[hits.index, 'delta_rt_min'] = residual
            rows.loc[hits.index, 'extrapolated'] = ~hits.acyl_carbon.between(low, high)
            rows.loc[hits.index, 'ecn_status'] = np.where(residual.abs().le(rt_window_min + 1e-12),
                                                         'within_window', 'outside_window')
            records.append((model_id, sample, mode, adduct, family, double_bonds, curve['拟合类型'],
                            json.dumps(curve['参数']), curve['R²'], low, high, curve['fit_point_count'],
                            curve['fit_strategy'], curve['内点数']))
        _review_short_series(rows, group, curves, SHORT_SERIES_IUP_TOLERANCE_MIN)
    rows['rt_verified'] = rows.ecn_status.isin(RT_PASSED)
    return ECNReview(source, rows, pd.DataFrame(records, columns=MODEL_FIELDS), rt_window_min, alignment, merge, exclude_isf)


def _combine_samples(peaks: pd.DataFrame, precursor_ppm: float | None, precursor_da: float | None = None) -> bool:
    if len(peaks) <= 1:
        return True
    mz, rt = peaks.observed_mz, peaks.apex_rt_min
    tolerance = precursor_da if precursor_da is not None else mz.min() * precursor_ppm * 1e-6
    return (not peaks.sample_id.duplicated().any() and np.isfinite(mz).all() and np.isfinite(rt).all()
            and mz.min() > 0 and rt.min() >= 0 and mz.max() - mz.min() <= tolerance
            and rt.max() - rt.min() <= AREA_RT_SPAN_MIN + 1e-12)


def _area_groups(rows: pd.DataFrame, source: AnnotationSource, include: pd.Series) -> list[pd.DataFrame]:
    groups = []
    peak_key = ['sample_id', 'native_scan_id' if source.by_spectrum else 'xcms_peak_id']
    # Rejected acquisitions must not block combining the selected peaks across samples.
    if source.by_spectrum:
        rows = rows.loc[include]
    for _, lipid in rows.groupby([*IDENTITY, 'ecn_status'], sort=False):
        peaks = lipid.drop_duplicates(peak_key)
        if _combine_samples(peaks, source.precursor_ppm, source.precursor_da):
            selections = (lipid,)
        else:
            selections = (part for _, part in lipid.groupby(peak_key, sort=False))
        for group in selections:
            retained = group.loc[include.loc[group.index]]
            if not retained.empty:
                groups.append(retained)
    return sorted(groups, key=lambda group: group.index[0])


def _report_fit_columns(review):
    models = review.models.copy()
    models['Fit Type'] = models.fit_type
    def equation(value, offset=0.):
        terms = json.loads(value)
        terms[-1] += offset
        powers = ('x²', 'x', '') if len(terms) == 3 else ('x', '')
        expression = f'y = {terms[0]:.4f}{powers[0]}'
        for number, power in zip(terms[1:], powers[1:]):
            expression += f" {'-' if number < 0 else '+'} {abs(number):.4f}{power}"
        return expression

    models['Equation'] = models.coefficients.map(equation)
    models['R^2'] = models.r_squared
    for column in REPORT_FIT_FIELDS[3:]:
        models[column] = None
    rows = review.rows.drop(columns=['iup_reference', *SPECTRAL_FIELDS], errors='ignore')
    indexed = models.set_index('model_id')
    for column in REPORT_FIT_FIELDS[:3]:
        rows[column] = rows.model_id.map(indexed[column])
    shifted = rows.loc[rows.model_id.notna() & rows.rt_shift_min.ne(0)]
    for (model, shift), group in shifted.groupby(['model_id', 'rt_shift_min']):
        rows.loc[group.index, 'Equation'] = equation(indexed.at[model, 'coefficients'], shift)
    rows['Fit Type'] = rows['Fit Type'].fillna('Unmodeled')
    rows['TheorRT(min)'] = rows.predicted_rt_min
    rows['ΔRT(min)'] = rows.delta_rt_min
    rows['δRT(%)'] = rows.delta_rt_min.div(rows.predicted_rt_min.where(rows.predicted_rt_min.ne(0))).mul(100)
    return rows, models


def _representative_order(rows, *, rt_filter=False):
    """When filtering by RT, choose the closest passing acquisition in a repeat group."""
    distance = rows.delta_rt_min.abs().round(12)
    # Before fitting, and for series without an ECN prediction, there is
    # no RT distance to compare. Prefer a measured feature, then score.
    ordered = rows.assign(linked=rows.xcms_peak_id.notna(), abs_delta=distance)
    priority = ['linked', 'abs_delta']
    if rt_filter:
        priority.reverse()
    return ordered.sort_values(
        ['rt_verified', *priority, 'total_score', 'rank', 'annotation_excel_row'],
        ascending=[False, *[key == 'abs_delta' for key in priority], False, True, True], na_position='last')


def _redundant_spectra(eligible, source):
    """Suppress standalone copies in the summary without assigning them to a distant peak."""
    redundant = []
    if not source.by_spectrum or not eligible.xcms_peak_id.isna().any():
        return redundant
    for _, block in eligible.loc[_explicit_chains(eligible)].groupby(IDENTITY, sort=False):
        if len(block) < 2:
            continue
        linked = block.loc[block.xcms_peak_id.notna()]
        if linked.empty:
            continue
        for hit in block.loc[block.xcms_peak_id.isna()].itertuples():
            # Keep evidence passing RT if every measured alternative fails.
            # A nearby copy in the same repeat group is traced to its winner below.
            candidates = linked.loc[linked.rt_verified] if hit.rt_verified else linked
            if candidates.empty or not np.isfinite(hit.observed_mz) or hit.observed_mz <= 0:
                continue
            masses = candidates.observed_mz
            limit = (source.precursor_da if source.precursor_da is not None else
                     np.minimum(masses, hit.observed_mz) * source.precursor_ppm * 1e-6)
            close = candidates.loc[masses.gt(0) & (masses - hit.observed_mz).abs().le(limit + 1e-12)]
            if not close.empty and not close.repeat_group.eq(hit.repeat_group).any():
                redundant.append(hit.Index)
    return redundant


def annotation_selection(review: ECNReview, *, exclude_outside: bool = False,
                         verified_only: bool = False, exclude_isf: bool | None = None) -> pd.Series:
    """Filter individual scans before resolving repeated chain annotations."""
    if (exclude_outside or verified_only) and review.rt_window_min is None:
        raise ValueError('Run ECN review first.')
    rows = review.rows
    reasons = pd.Series('selected', index=rows.index, dtype=object)
    if verified_only:
        reasons.loc[~rows.rt_verified] = 'not_verified'
    elif exclude_outside:
        reasons.loc[rows.ecn_status.isin(RT_FAILED)] = 'rt_failed'
    if exclude_isf is None:
        exclude_isf = review.exclude_isf
    if exclude_isf:
        reasons.loc[rows.possible_isf.notna()] = 'possible_isf'
    if review.merge_repeats:
        eligible = rows.loc[reasons.eq('selected')]
        redundant = _redundant_spectra(eligible, review.source)
        reasons.loc[redundant] = 'ms2_only_duplicate'
        ordered = _representative_order(eligible.drop(index=redundant),
                                        rt_filter=exclude_outside or verified_only)
        reasons.loc[ordered.index[ordered.duplicated('repeat_group')]] = 'duplicate'
    return reasons


def _add_aligned_areas(exported, rows, measurements, peaks, headers):
    """Allow an unambiguous MS1-only peer to contribute area, never an identification."""
    keys = ['sample_id', 'polarity', 'xcms_peak_id']
    lookup = peaks.set_index(keys).group_id
    attached = rows.join(lookup, on=keys).dropna(subset=['group_id'])
    # Do not transfer an ambiguous peak to two chain assignments or adducts.
    count = attached.drop_duplicates(['group_id', *IDENTITY]).groupby('group_id').size()
    membership = measurements.join(lookup, on=keys).dropna(subset=['group_id'])
    assigned = membership[['group_id', 'report_id']].drop_duplicates()
    assigned = assigned.loc[assigned.group_id.isin(count.index[count.eq(1)])]
    assigned = assigned.loc[~assigned.group_id.duplicated(keep=False)]
    if assigned.empty:
        return
    peers = peaks.merge(assigned, on='group_id')
    linked = pd.MultiIndex.from_frame(attached[keys])
    peers = peers.loc[~pd.MultiIndex.from_frame(peers[keys]).isin(linked) & peers.peak_area.notna()]
    occupied = set(zip(measurements.report_id, measurements.sample_id))
    positions = dict(zip(exported.report_id, exported.index))
    sources = {}
    for peer in peers.itertuples():
        if (peer.report_id, peer.sample_id) in occupied:
            continue
        index = positions[peer.report_id]
        exported.at[index, headers[peer.sample_id]] = peer.peak_area
        sources.setdefault(index, []).append(peer.sample_id)
    if sources:
        exported['MS1 only'] = pd.Series({i: ', '.join(sorted(ids)) for i, ids in sources.items()})


def annotation_report_tables(review: ECNReview, *, exclude_outside: bool = False,
                             verified_only: bool = False, exclude_isf: bool | None = None) -> dict[str, pd.DataFrame]:
    source = review.source
    if exclude_isf is None:
        exclude_isf = review.exclude_isf
    reasons = annotation_selection(review, exclude_outside=exclude_outside, verified_only=verified_only,
                                   exclude_isf=exclude_isf)
    include = reasons.eq('selected')
    rows, models = _report_fit_columns(review)
    samples = source.samples
    sample_headers = samples.set_index('sample_id').area_column.to_dict()
    rows['ecn_status'] = rows.ecn_status.map(STATUS_NAMES)
    report_ids = pd.Series(pd.NA, dtype='Int64', index=rows.index)
    fields = ('lipid_name', 'adduct', 'polarity', 'resolution_level', 'observed_mz', 'apex_rt_min', 'total_score')
    if source.by_spectrum:
        fields += ('native_scan_id', 'ecn_rt_min', 'ecn_rt_source', 'xcms_peak_id')
    if review.merge_repeats or source.by_spectrum or review.alignment is not None:
        # Do not merge repeat acquisitions or pool a different sample's decision.
        ordered = rows.loc[include].sort_values('ecn_status', key=lambda s: s.map(_STATUS_ORDER), kind='stable')
        report_ids.loc[ordered.index] = np.arange(1, len(ordered) + 1)
    else:
        groups = _area_groups(rows, source, include)
        groups.sort(key=lambda group: _STATUS_ORDER[group.ecn_status.iloc[0]])
        for report_id, group in enumerate(groups, 1):
            report_ids.loc[group.index] = report_id

    kept = rows.loc[include].assign(report_id=report_ids.loc[include])
    representatives = kept.drop_duplicates('report_id').sort_values('report_id')
    exported = representatives[['report_id', *fields]].assign(
        representative_sample=representatives.sample_id, ecn_status=representatives.ecn_status,
        representative_ecn_status=representatives.ecn_status)
    exported = pd.concat([exported, representatives[list(REPORT_FIT_FIELDS)]], axis=1)
    # One measured area per sample and report row. Keep true zeroes and missing areas distinct.
    measurements = kept
    merged_into = pd.Series(pd.NA, dtype='Int64', index=rows.index)
    if reasons.eq('duplicate').any():
        winners = kept.set_index('repeat_group').report_id
        duplicates = rows.loc[reasons.eq('duplicate')].copy()
        duplicates['report_id'] = duplicates.repeat_group.map(winners)
        merged_into.loc[duplicates.index] = duplicates.report_id
        # Use a whole acquisition per sample, including its own apex and area.
        candidates = pd.concat([kept, _representative_order(duplicates, rt_filter=exclude_outside or verified_only)])
        measurements = candidates.drop_duplicates(['report_id', 'sample_id'])
    areas = measurements.groupby(['report_id', 'sample_id'], sort=False).peak_area
    if areas.nunique().gt(1).any():
        raise ValueError('Conflicting areas for the same peak in one sample.')
    matrix = areas.first().unstack('sample_id').reindex(columns=list(sample_headers)).rename(columns=sample_headers)
    exported = exported.join(matrix, on='report_id').reset_index(drop=True)
    if review.alignment is not None and review.merge_repeats:
        _add_aligned_areas(exported, rows, measurements, review.alignment.features, sample_headers)
    area_used = measurements.index[measurements.peak_area.notna()]
    notes = {}
    for measurement in measurements.loc[area_used].itertuples():
        if pd.notna(measurement.quantitation_source) and measurement.quantitation_source == 'overlap_eic':
            note = f'{measurement.sample_id} · EIC'
        else:
            continue
        notes.setdefault(measurement.report_id, []).append(note)
    if notes:
        exported['Area source'] = exported.report_id.map({k: ', '.join(v) for k, v in notes.items()})
    provenance = rows.assign(area_used=rows.index.isin(area_used),
                             report_id=report_ids, merged_into=merged_into, included=include,
                             selection_reason=reasons, source_sheet=source.sheet)
    # A merged row may contain evidence from more than one injection. Preserve
    # warnings on nonwinning spectra without attributing them to the winner.
    for key in ('possible_isf', 'possible_isotope'):
        if key not in provenance or not provenance[key].notna().any():
            continue
        flagged = provenance.dropna(subset=[key])
        by_report = {}
        for item in flagged.itertuples():
            rid = item.report_id if item.included else item.merged_into
            if pd.notna(rid):
                prefix = f'{item.sample_id} ' if len(samples) > 1 else ''
                by_report.setdefault(rid, {})[prefix + getattr(item, key)] = None
        if by_report:
            exported[key] = exported.report_id.map({k: ' / '.join(v) for k, v in by_report.items()})
    ordered_review = provenance.sort_values('ecn_status', key=lambda s: s.map(_STATUS_ORDER), kind='stable')
    settings = pd.DataFrame({
        'parameter': ['source_workbook', 'area_rt_span_min', 'area_precursor_ppm', 'area_precursor_da', 'ecn_rt_window_min', 'exclude_ecn_outside_window',
                      'verified_only', 'iup_order_tolerance_min', 'source_sheet', 'merge_nearby_repeats', 'repeat_span_min', 'joint_fit'],
        'value': [str(source.path), AREA_RT_SPAN_MIN, source.precursor_ppm, source.precursor_da, review.rt_window_min, exclude_outside,
                  verified_only, SHORT_SERIES_IUP_TOLERANCE_MIN, source.sheet,
                  review.merge_repeats, RT_SPAN,
                  review.alignment is not None and review.alignment.offsets.status.eq('Aligned').any()],
    })
    settings.loc[len(settings)] = ['exclude_possible_isf', exclude_isf]
    trace = [*SOURCE_FIELDS, 'area_used', 'quantitation_source', 'source_sheet', 'ecn_rt_min', 'ecn_rt_source',
             'selection_reason', 'merged_into']
    trace.extend(key for key in ('possible_isf', 'possible_isotope') if key in provenance)
    tables = {'identification_table': exported, 'samples': samples, 'area_sources': provenance[trace],
              'ecn_review': ordered_review, 'ecn_models': models, 'report_settings': settings}
    if review.alignment is not None:
        tables['aligned_features'] = review.alignment.matrix
        tables['rt_alignment'] = review.alignment.offsets
    return tables


def _export_table(source: AnnotationSource, path: Path, review: ECNReview | None = None, *,
                  on_gap=None, exclude_isf: bool = False) -> Path:
    """Keep acquisition evidence in the source workbook and export only the flat table."""
    from .gap_filling import fill_missing_areas

    if review is None:
        if exclude_isf:
            source = replace(source, annotations=source.annotations.loc[source.annotations.possible_isf.isna()])
        table = identification_table(source)
        ms1_only = None
    else:
        tables = annotation_report_tables(review, exclude_isf=exclude_isf)
        report = tables['identification_table']
        table = identification_table(source, report, tables['area_sources'],
                                     show_rt=review.rt_window_min is not None)
        ms1_only = report.get('MS1 only')
        fills = fill_missing_areas(review, report, tables['area_sources'], on_gap)
        for (index, column), area in fills.items():
            if not pd.isna(table.at[index, column]):
                raise ValueError('Gap filling cannot replace a measured area.')
            table.at[index, column] = area
    return write_annotation_table(table, path, source=source.path, expected_stamp=source.stamp,
                                  ms1_only=ms1_only)


def export_annotation_report(review: ECNReview, path: Path, *, on_gap=None, exclude_isf: bool | None = None) -> Path:
    """Keep all RT statuses and honor the in-source fragment option used for fitting."""
    if exclude_isf is None:
        exclude_isf = review.exclude_isf
    if review.rt_window_min is None:
        return export_annotations(review.source, path, on_gap=on_gap, exclude_isf=exclude_isf)
    if exclude_isf != review.exclude_isf:
        review = refit_coelution(review, exclude_isf)
    return _export_table(review.source, path, review, on_gap=on_gap, exclude_isf=exclude_isf)


def annotation_export_name(path: Path, sheet: str, *, reviewed: bool = False) -> str:
    level = 'ms2' if sheet == 'spectrum_matches' else 'peak'
    kind = 'ecn' if reviewed else 'annotations'
    return f'{path.stem}_{level}_{kind}.xlsx'


def export_annotations(source: AnnotationSource, path: Path, *, joint: bool = True,
                       merge_repeats: bool | None = None, on_gap=None, exclude_isf: bool = False) -> Path:
    """Export the selected results without fitting or adding RT columns."""
    review = None
    if merge_repeats is True or (merge_repeats is None and len(source.samples) > 1):
        rows, alignment, merge = _prepare_candidates(source, joint=joint, merge_repeats=merge_repeats)
        if merge:
            review = ECNReview(source, rows, pd.DataFrame(columns=MODEL_FIELDS),
                               alignment=alignment, merge_repeats=merge)
    return _export_table(source, path, review, on_gap=on_gap, exclude_isf=exclude_isf)
