"""Post-identification ECN assessment and measured sample-area export."""
from __future__ import annotations

from dataclasses import dataclass, replace
import json
import math
from pathlib import Path
import re

import numpy as np
import pandas as pd

from .library_catalog import normalize_result_names, reported_library_name
from .result_writer import SCAN_ID_DTYPES, copy_identification_bundle, workbook_stamp
from .rt_iup import RTIUPConfig, fit_ecn, predict_values


AREA_RT_SPAN_MIN = 0.20
DEFAULT_ECN_WINDOW_MIN = RTIUPConfig().rt_window_min
SHORT_SERIES_IUP_TOLERANCE_MIN = 0.10
ANNOTATION_FIELDS = ('source_path', 'polarity', 'xcms_peak_id', 'lipid_name', 'adduct',
                     'observed_mz', 'apex_rt_min', 'peak_area')
OPTIONAL_FIELDS = ('rank', 'total_score', 'resolution_level', 'native_scan_id', 'feature_source', 'observed_rt')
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
REPORT_FIT_FIELDS = ('Fit Type', 'Equation', 'R^2', 'TheorRT(min)', 'ΔRT(min)', 'δRT(%)')
STATUS_NAMES = {'not_run': 'Not reviewed', 'unmodeled': 'Unmodeled', 'iup_failed': 'Unmodeled',
                'iup_verified': 'IUP Verified', 'within_window': 'ECN Verified', 'outside_window': 'Outside window'}
_STATUS_ORDER = {'ECN Verified': 0, 'IUP Verified': 0, 'Outside window': 1, 'Unmodeled': 2, 'Not reviewed': 3}


@dataclass(frozen=True)
class AnnotationSource:
    path: Path
    stamp: tuple[int, int, int]
    annotations: pd.DataFrame
    samples: pd.DataFrame
    precursor_ppm: float


@dataclass(frozen=True)
class ECNReview:
    source: AnnotationSource
    rows: pd.DataFrame
    models: pd.DataFrame
    rt_window_min: float | None = None


def load_annotation_source(path: Path) -> AnnotationSource:
    path = path.resolve()
    stamp = workbook_stamp(path)
    with pd.ExcelFile(path, engine='openpyxl') as workbook:
        if not {'annotations', 'input_files'} <= set(workbook.sheet_names):
            raise ValueError('Open a results workbook containing annotations and input_files.')
        options = dict(keep_default_na=False, na_values=[''])
        annotations = pd.read_excel(workbook, sheet_name='annotations', dtype=SCAN_ID_DTYPES, **options)
        samples = pd.read_excel(workbook, sheet_name='input_files', usecols=['source_file', 'source_path'], **options)
        settings = pd.read_excel(workbook, sheet_name='parameters', **options) if 'parameters' in workbook.sheet_names else None
    if workbook_stamp(path) != stamp:
        raise ValueError('The source workbook changed. Reopen it to continue.')
    targeted = settings is not None and settings.set_index('parameter').value.get('feature_detection') == 'target_list (no XCMS)'
    if targeted and 'peak_area' not in annotations:
        annotations['peak_area'] = np.nan
    missing = set(ANNOTATION_FIELDS) - set(annotations)
    if missing and not annotations.empty:
        raise ValueError('Missing annotation fields: ' + ', '.join(sorted(missing)))
    if samples.empty or samples.isna().any().any() or samples.source_path.duplicated().any():
        raise ValueError('Sample files in input_files are missing or duplicated.')

    # Preserve the workbook's sample and annotation order, including samples
    # with no annotations and measurements with a genuine area of zero.
    samples.insert(0, 'sample_id', [f'S{i:02d}' for i in range(1, len(samples) + 1)])
    samples['area_column'] = samples.sample_id + ' | ' + samples.source_file.astype(str)
    annotations = normalize_result_names(annotations.reindex(columns=ANNOTATION_FIELDS + OPTIONAL_FIELDS))
    annotations.insert(0, 'annotation_excel_row', np.arange(len(annotations)) + 2)
    annotations['sample_id'] = annotations.source_path.map(samples.set_index('source_path').sample_id)
    keys = ['sample_id', 'xcms_peak_id', 'polarity', 'lipid_name', 'adduct']
    if annotations[keys].isna().any().any():
        raise ValueError('An annotation lacks the sample, peak, polarity, lipid name or adduct.')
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
    annotations['ecn_rt_min'] = annotations.apex_rt_min
    annotations['ecn_rt_source'] = np.where(annotations.apex_rt_min.notna(), 'ms1_apex', '')
    fallback = annotations.feature_source.eq('target_list') & annotations.apex_rt_min.isna()
    observed = pd.to_numeric(annotations.observed_rt, errors='coerce')
    fallback &= np.isfinite(observed) & observed.ge(0)
    annotations.loc[fallback, 'ecn_rt_min'] = observed[fallback]
    annotations.loc[fallback, 'ecn_rt_source'] = 'ms2_acquisition'
    annotations['resolution_level'] = annotations.resolution_level.fillna('')
    tolerance = None if settings is None else settings.set_index('parameter').value.get('precursor_ppm')
    ppm = float(tolerance) if pd.notna(tolerance) else 10.0
    if not math.isfinite(ppm) or ppm <= 0:
        raise ValueError('Invalid MS1 mass tolerance in the workbook.')
    return AnnotationSource(path, stamp, annotations, samples, ppm)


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
                                     iup_reference='', rt_verified=False)
    return ECNReview(source, rows, pd.DataFrame(columns=MODEL_FIELDS))


def _review_short_series(rows, group, curves, tolerance):
    for (family, db), series in group.groupby(['ecn_family', 'acyl_double_bonds'], sort=False):
        medians = series.loc[series['rank'].eq(1)].groupby('acyl_carbon').ecn_rt_min.median()
        if medians.empty or len(medians) > 2:
            continue
        candidates = [c for c in curves if c['细类'] == family and c['不饱和度'] != db]
        if not candidates:
            continue
        inversion = (len(medians) == 2 and medians.iloc[1] < medians.iloc[0] - tolerance - 1e-12)
        for idx, row in series.iterrows():
            x = row.acyl_carbon
            covered = [c for c in candidates if c['x最小'] <= x <= c['x最大']]
            if not covered:
                continue
            passed = not inversion
            evidence = []
            if inversion:
                evidence.append(f'Two-point inversion: C{medians.index[0]:g} {medians.iloc[0]:.3f} > '
                                f'C{medians.index[1]:g} {medians.iloc[1]:.3f} min (tolerance {tolerance:g} min)')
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


def assess_ecn(source: AnnotationSource, rt_window_min: float = DEFAULT_ECN_WINDOW_MIN) -> ECNReview:
    if not math.isfinite(rt_window_min) or rt_window_min <= 0:
        raise ValueError('The ECN RT window must be finite and positive.')
    rows = initial_review(source).rows
    rows['ecn_status'] = 'unmodeled'
    coordinates = [_ecn_coordinates(str(name)) for name in rows.lipid_name]
    terms = ['ecn_family', 'acyl_carbon', 'acyl_double_bonds']
    rows[terms] = pd.DataFrame(coordinates, columns=terms, index=rows.index)
    qualified = rows.loc[rows.ecn_family.notna() & np.isfinite(rows.ecn_rt_min) & rows.ecn_rt_min.ge(0)]
    config = replace(RTIUPConfig(), rt_window_min=rt_window_min)
    records = []
    # Raw apex times are comparable within their own file and ion channel.
    for (sample, mode, adduct), group in qualified.groupby(['sample_id', 'polarity', 'adduct'], sort=False):
        training = group.loc[group['rank'].eq(1)].drop_duplicates(['xcms_peak_id', *terms])
        if training.empty:
            continue
        rows.loc[training.index, 'fit_input'] = True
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
            rows.loc[hits.index, 'predicted_rt_min'] = predicted
            rows.loc[hits.index, 'delta_rt_min'] = residual
            rows.loc[hits.index, 'extrapolated'] = ~hits.acyl_carbon.between(low, high)
            rows.loc[hits.index, 'ecn_status'] = np.where(residual.abs().le(rt_window_min + 1e-12),
                                                         'within_window', 'outside_window')
            records.append((model_id, sample, mode, adduct, family, double_bonds, curve['拟合类型'],
                            json.dumps(curve['参数']), curve['R²'], low, high, curve['fit_point_count'],
                            curve['fit_strategy'], curve['内点数']))
        _review_short_series(rows, group, curves, SHORT_SERIES_IUP_TOLERANCE_MIN)
    rows['rt_verified'] = rows.ecn_status.isin(RT_PASSED)
    return ECNReview(source, rows, pd.DataFrame(records, columns=MODEL_FIELDS), rt_window_min)


def _combine_samples(peaks: pd.DataFrame, precursor_ppm: float) -> bool:
    if len(peaks) <= 1:
        return True
    mz, rt = peaks.observed_mz, peaks.apex_rt_min
    return (not peaks.sample_id.duplicated().any() and np.isfinite(mz).all() and np.isfinite(rt).all()
            and mz.min() > 0 and rt.min() >= 0 and mz.max() - mz.min() <= mz.min() * precursor_ppm * 1e-6
            and rt.max() - rt.min() <= AREA_RT_SPAN_MIN + 1e-12)


def _area_groups(rows: pd.DataFrame, precursor_ppm: float, include: pd.Series) -> list[pd.DataFrame]:
    groups = []
    peak_key = ['sample_id', 'xcms_peak_id']
    identity = ['lipid_name', 'adduct', 'polarity', 'resolution_level']
    for _, lipid in rows.groupby(identity, sort=False):
        peaks = lipid.drop_duplicates(peak_key)
        selections = (lipid,) if _combine_samples(peaks, precursor_ppm) else (part for _, part in lipid.groupby(peak_key, sort=False))
        for group in selections:
            retained = group.loc[include.loc[group.index]]
            if not retained.empty:
                groups.append(retained)
    return sorted(groups, key=lambda group: group.index[0])


def _report_fit_columns(review):
    models = review.models.copy()
    models['Fit Type'] = models.fit_type
    equations = []
    for value in models.coefficients:
        terms = json.loads(value)
        powers = ('x²', 'x', '') if len(terms) == 3 else ('x', '')
        expression = f'y = {terms[0]:.4f}{powers[0]}'
        for number, power in zip(terms[1:], powers[1:]):
            expression += f" {'-' if number < 0 else '+'} {abs(number):.4f}{power}"
        equations.append(expression)
    models['Equation'] = equations
    models['R^2'] = models.r_squared
    for column in REPORT_FIT_FIELDS[3:]:
        models[column] = None
    rows = review.rows.drop(columns='iup_reference')
    indexed = models.set_index('model_id')
    for column in REPORT_FIT_FIELDS[:3]:
        rows[column] = rows.model_id.map(indexed[column])
    rows['Fit Type'] = rows['Fit Type'].fillna('Unmodeled')
    rows['TheorRT(min)'] = rows.predicted_rt_min
    rows['ΔRT(min)'] = rows.delta_rt_min
    rows['δRT(%)'] = rows.delta_rt_min.div(rows.predicted_rt_min.where(rows.predicted_rt_min.ne(0))).mul(100)
    return rows, models


def annotation_report_tables(review: ECNReview, *, exclude_outside: bool = False,
                             verified_only: bool = False) -> dict[str, pd.DataFrame]:
    if (exclude_outside or verified_only) and review.rt_window_min is None:
        raise ValueError('Run ECN review first.')
    source = review.source
    rows, models = _report_fit_columns(review)
    samples = source.samples
    sample_headers = samples.set_index('sample_id').area_column.to_dict()
    include = ~rows.ecn_status.isin(RT_FAILED) if exclude_outside else pd.Series(True, index=rows.index)
    if verified_only:
        include = rows.rt_verified
    rows['ecn_status'] = rows.ecn_status.map(STATUS_NAMES)
    report_ids = pd.Series(pd.NA, dtype='Int64', index=rows.index)
    fields = ('lipid_name', 'adduct', 'polarity', 'resolution_level', 'observed_mz', 'apex_rt_min', 'total_score')
    records = []
    groups = _area_groups(rows, source.precursor_ppm, include)
    groups.sort(key=lambda group: _STATUS_ORDER[group.ecn_status.iloc[0]])
    for report_id, group in enumerate(groups, 1):
        report_ids.loc[group.index] = report_id
        # One area per local peak. Original candidate rows and rank remain in
        # the source sheets and the row-to-cell audit.
        if group.groupby('sample_id').peak_area.nunique().gt(1).any():
            raise ValueError('Conflicting areas for the same peak in one sample.')
        first = group.iloc[0]
        areas = group.groupby('sample_id', sort=False).peak_area.first()
        records.append({'report_id': report_id, **first[list(fields)].to_dict(),
                        'representative_sample': first.sample_id,
                        'representative_ecn_status': first.ecn_status,
                        **first[list(REPORT_FIT_FIELDS)].to_dict(),
                        'ecn_status': first.ecn_status,
                        **{sample_headers[sample]: value for sample, value in areas.items()}})

    exported = pd.DataFrame(records, columns=['report_id', *fields, 'representative_sample', 'ecn_status',
                            'representative_ecn_status', *REPORT_FIT_FIELDS, *sample_headers.values()])
    provenance = rows.assign(report_id=report_ids, included=include)
    ordered_review = provenance.sort_values('ecn_status', key=lambda s: s.map(_STATUS_ORDER), kind='stable')
    settings = pd.DataFrame({
        'parameter': ['source_workbook', 'area_rt_span_min', 'area_precursor_ppm', 'ecn_rt_window_min', 'exclude_ecn_outside_window',
                      'verified_only', 'iup_order_tolerance_min'],
        'value': [str(source.path), AREA_RT_SPAN_MIN, source.precursor_ppm, review.rt_window_min, exclude_outside,
                  verified_only, SHORT_SERIES_IUP_TOLERANCE_MIN],
    })
    return {'identification_table': exported, 'samples': samples, 'area_sources': provenance[list(SOURCE_FIELDS)],
            'ecn_review': ordered_review, 'ecn_models': models, 'report_settings': settings}


def export_annotation_report(review: ECNReview, path: Path, *, exclude_outside: bool = False,
                             verified_only: bool = False) -> Path:
    tables = annotation_report_tables(review, exclude_outside=exclude_outside, verified_only=verified_only)
    return copy_identification_bundle(review.source.path, path, report_tables=tables, expected_stamp=review.source.stamp)
