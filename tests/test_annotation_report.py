import os
from pathlib import Path

import pandas as pd
import pytest

from sphingolipid_toolkit.annotation_report import (
    _ecn_coordinates, annotation_report_tables, assess_ecn, export_annotation_report,
    initial_review, load_annotation_source,
)
from sphingolipid_toolkit.result_writer import write_identification_workbook
from sphingolipid_toolkit.library_catalog import reported_library_name


@pytest.mark.parametrize('legacy, standard', [
    ('Cer(t18:1/29:0)(dOH)', 'Cer(t18:1/29:0;O2)'),
    ('Cer(t18:0/24:3)(tOH)', 'Cer(t18:0/24:3;O3)'),
    ('Cer(d18:1/14:2)(dOH)', 'Cer(d18:1/14:2;O2)'),
    ('HexCer(t18:0/16:1)(dOH)', 'HexCer(t18:0/16:1;O2)'),
])
def test_polyhydroxy_acyl_legacy_and_standard_share_a_family(legacy, standard):
    assert reported_library_name(legacy) == reported_library_name(standard) == standard
    assert _ecn_coordinates(legacy) == _ecn_coordinates(standard)
    family, carbon, unsaturation = _ecn_coordinates(legacy)
    assert family.replace('x:y', f'{carbon}:{unsaturation}') == standard
    assert reported_library_name('Cer(t47:1)(dOH)-2H2O') == 'Cer(t47:1;O2)-2H2O'
    assert reported_library_name('Cer(t18:1/x:y)(dOH)') == 'Cer(t18:1/x:y;O2)'


def test_report_order_and_polyhydroxy_coverage(tmp_path):
    records = [
        ('Cer(t18:1/18:0)(tOH)', 6.0, 1),
        ('Cer(t18:1/18:0)(dOH)', 9.0, 2),
        ('Cer(t18:1/17:1)(dOH)', 7.4, 1),
        ('Cer(t18:1/16:0)(dOH)', 7.0, 1),
        ('Cer(t18:1/18:1;O2)', 8.5, 1),
        ('Cer(t18:1/18:0;O2)', 8.0, 1),
        ('Cer(t18:1/20:0;O2)', 9.0, 1),
        ('Cer(t18:1/20:0;O2)', 8.5, 2),
    ]
    rows = [dict(source_path='qc', xcms_peak_id=f'P{i}', polarity='+', adduct='[M+H]+',
                 lipid_name=name, observed_mz=600+i, apex_rt_min=rt, rank=rank, peak_area=i)
            for i, (name, rt, rank) in enumerate(records)]
    path = write_identification_workbook({
        'annotations': pd.DataFrame(rows),
        'input_files': pd.DataFrame({'source_path':['qc'], 'source_file':['qc.mzML']}),
    }, tmp_path/'qc.xlsx')
    review = assess_ecn(load_annotation_source(path))
    assert review.models.ecn_family.tolist() == ['Cer(t18:1/x:y;O2)']
    assert review.rows.ecn_status.tolist() == ['unmodeled', 'outside_window', 'iup_verified', 'within_window',
                                             'iup_failed', 'within_window', 'within_window', 'outside_window']
    tables = annotation_report_tables(review)
    for sheet in ('identification_table', 'ecn_review'):
        exported = tables[sheet]
        assert exported.observed_mz.tolist() == [602, 603, 605, 606, 601, 607, 600, 604]
        assert exported.report_id.tolist() == list(range(1, 9))
        assert exported.ecn_status.tolist() == ['IUP Verified'] + ['ECN Verified']*3 + ['Outside window']*2 + ['Unmodeled']*2
        assert not {'IUP Reference', 'iup_reference'}.intersection(exported.columns)
        unfit = exported[exported['Fit Type'].eq('Unmodeled')]
        assert len(unfit) == 3
        assert unfit[['Equation', 'R^2', 'TheorRT(min)', 'ΔRT(min)', 'δRT(%)']].isna().all().all()
    assert tables['area_sources'].report_id.tolist() == [7, 5, 1, 2, 8, 3, 4, 6]


@pytest.fixture
def result_workbook(tmp_path):
    paths = [str(tmp_path / folder / '=sample.mzML') for folder in ('a', 'b', 'unused')]

    def candidate(file, peak, carbon, mz, rt, area, *, rank=1, name=None):
        return dict(source_path=paths[file], xcms_peak_id=peak, polarity='-', adduct='[M-H]-',
                    lipid_name=name or f'Cer(d18:1/{carbon}:0)', observed_mz=mz, apex_rt_min=rt,
                    peak_area=area, rank=rank, total_score=91.25, resolution_level='chain_level',
                    native_scan_id='00121', ms2_evidence_json='{"evidence":"' + 'x'*33000 + '"}')

    rows = [
        candidate(0, 'CP1', 16, 536.50, 10.0, 105),
        candidate(0, 'CP2', 18, 564.50, 11.0, 210),
        candidate(0, 'CP3', 20, 592.50, 12.0, 317),
        candidate(0, 'CP4', 22, 620.50, 14.4, 448, rank=2),
        candidate(0, 'CP4', 22, 620.50, 14.4, 448, rank=2, name='Cer(d40:1)'),
        candidate(1, 'CP1', 16, 536.5001, 10.12, 0),
        candidate(1, 'CP2', 18, 564.50, 11.6, 221, rank=2),
        candidate(1, 'CP3', 20, 592.50, 12.05, 333, rank=2),
        candidate(1, 'CP4', 20, 592.50, 12.1, 445, rank=2),
    ]
    path = tmp_path / 'original.xlsx'
    return write_identification_workbook({
        'annotations': pd.DataFrame(rows),
        'features': pd.DataFrame({'annotation_status': ['identified']}),
        'input_files': pd.DataFrame({'source_file': ['=sample.mzML']*3, 'source_path': paths}),
        'parameters': pd.DataFrame({'parameter': ['precursor_ppm'], 'value': [10]}),
    }, path)


def test_ecn_applies_local_top1_model_without_reranking_or_inventing_chains(result_workbook):
    source = load_annotation_source(result_workbook)
    review = assess_ecn(source)
    assert review.models.sample_id.tolist() == ['S01']
    assert review.models[['fit_strategy', 'fit_inliers', 'final_inlier_count']].values.tolist() == [['IOLS', 3, 3]]
    assert review.rows.ecn_status.tolist() == (['within_window']*3 + ['outside_window'] + ['unmodeled']*5)
    assert review.rows.fit_input.tolist()[:5] == [True, True, True, False, False]
    assert review.rows.loc[3, 'predicted_rt_min'] == pytest.approx(13)
    assert review.rows.loc[3, 'extrapolated']
    assert review.rows['rank'].tolist() == source.annotations['rank'].tolist()
    assert review.rows.total_score.tolist() == source.annotations.total_score.tolist()
    assert _ecn_coordinates('Cer 18:1;O2/22:0') == _ecn_coordinates('Cer(d18:1/22:0)')
    assert _ecn_coordinates('Cer(d18:1/h22:0)') != _ecn_coordinates('Cer(d18:1/22:0;O)')
    assert _ecn_coordinates('Cer(d40:1)') == (None, None, None)


def test_report_preserves_ambiguous_peaks_zero_areas_and_audit(result_workbook, tmp_path):
    source = load_annotation_source(result_workbook)
    report = annotation_report_tables(initial_review(source))
    first, second, unused = report['samples'].area_column
    area_table = report['identification_table']
    shared = area_table.loc[area_table.lipid_name.eq('Cer(d18:1/16:0)')].iloc[0]
    assert shared[first] == 105 and shared[second] == 0 and pd.isna(shared[unused])
    assert len(area_table.loc[area_table.lipid_name.eq('Cer(d18:1/18:0)')]) == 2
    assert len(area_table.loc[area_table.lipid_name.eq('Cer(d18:1/20:0)')]) == 3
    assert area_table[unused].isna().all()

    reviewed = assess_ecn(source)
    before = result_workbook.read_bytes()
    path = export_annotation_report(reviewed, tmp_path / 'report' / 'table.xlsx', exclude_outside=True)
    assert result_workbook.read_bytes() == before
    before_rows = pd.read_excel(result_workbook, sheet_name='annotations', dtype={'native_scan_id': str})
    copied = pd.read_excel(path, sheet_name='annotations', dtype={'native_scan_id': str})
    pd.testing.assert_frame_equal(copied, before_rows)
    assert copied.native_scan_id.iloc[0] == '00121'
    sidecar = Path(copied.evidence_file.iloc[0])
    assert (path.parent / sidecar).read_bytes() == (result_workbook.parent / sidecar).read_bytes()
    with pd.ExcelFile(path) as workbook:
        assert workbook.sheet_names[0] == 'identification_table'
        assert workbook.book['samples']['B2'].data_type == 's'
        output = pd.read_excel(workbook, sheet_name='identification_table')
        assert 'Cer(d18:1/22:0)' not in output.lipid_name.values
        assert 'Cer(d40:1)' in output.lipid_name.values
        trace = pd.read_excel(workbook, sheet_name='area_sources')
        omitted = trace.loc[~trace.included]
        assert omitted.annotation_excel_row.tolist() == [5] and omitted.report_id.isna().all()


def test_report_rejects_changed_source_and_can_export_an_empty_result(result_workbook, tmp_path):
    source = load_annotation_source(result_workbook)
    stat = result_workbook.stat()
    os.utime(result_workbook, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))
    target = tmp_path / 'stale.xlsx'
    with pytest.raises(ValueError, match='changed'):
        export_annotation_report(initial_review(source), target)
    assert not target.exists()

    empty = write_identification_workbook({'annotations': pd.DataFrame(columns=['lipid_name']),
                                            'input_files': source.samples[['source_file', 'source_path']]},
                                           tmp_path / 'empty.xlsx')
    reviewed = assess_ecn(load_annotation_source(empty))
    tables = annotation_report_tables(reviewed)
    assert reviewed.rows.empty and reviewed.models.empty
    assert tables['identification_table'].empty
    assert set(source.samples.area_column) <= set(tables['identification_table'].columns)
