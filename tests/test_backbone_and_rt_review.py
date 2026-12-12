from contextlib import closing
from dataclasses import replace
import gzip
import json
from pathlib import Path
import re

import pandas as pd
import pytest
from openpyxl import load_workbook

from sphingolipid_toolkit.annotation_report import (_ecn_coordinates, annotation_report_tables, assess_ecn,
    export_annotation_report, load_annotation_source, REPORT_FIT_FIELDS)
from sphingolipid_toolkit.backbone_support import BACKBONE_ION, supports_backbone_ion
from sphingolipid_toolkit.engine import IdentificationConfig, SphingolipidIdentifier, library_path
from sphingolipid_toolkit.result_writer import write_identification_workbook
from sphingolipid_toolkit._vendor.lipidgate.ms2.indexed_library import IndexedLibrary, write_library_index
from sphingolipid_toolkit._vendor.lipidgate.ms2.evidence_policy import _scoring_pools_for_fragment


CLASSES = ('Cer', 'HexCer', 'SM', 'Cer1P', 'SPB', 'LacCer', 'S1P', 'PE-Cer', 'CAEP',
           'PI-Cer', 'GM2', 'PG-Cer', 'GM3', 'Hex2HexNAcCer', 'LSM', 'HexSPB', 'Hex3Cer', 'N-methylCAEP')


def sample_record(cls):
    key = re.sub('[^A-Z0-9]', '', cls.upper())
    with closing(IndexedLibrary(library_path('+'), allowed_adducts=['[M+H]+'], allowed_class_keys=[key])) as bank:
        record = next(r for r in bank if supports_backbone_ion(cls, r.lipid_chain_name, r.adduct))
        return record, {k:bank.metadata[k] for k in ('version', 'rules_sha256')}


@pytest.mark.parametrize('cls', CLASSES)
def test_indexed_common_product(cls):
    record, _ = sample_record(cls)
    ion, = [f for f in record.fragments if abs(f.mz - 60.044390) < .0001]
    assert ion == BACKBONE_ION and ion.required_group is None
    assert _scoring_pools_for_fragment(record, ion, matched=True) == ('other',)


def test_msp_product_is_unique_in_target_classes():
    covered = set()
    path = library_path('+').with_suffix('.msp.gz')
    with gzip.open(path, 'rb') as stream:
        tail = b''
        for chunk in iter(lambda: stream.read(4 << 20), b''):
            blocks = (tail + chunk).split(b'\n\n')
            tail = blocks.pop()
            for block in blocks:
                if b'PrecursorType: [M+H]+\n' not in block:
                    continue
                cls = block.partition(b'CompoundClass: ')[2].partition(b'\n')[0].decode()
                name = block.partition(b'Name: ')[2].partition(b'\n')[0].decode()
                if cls not in CLASSES:
                    continue
                expected = supports_backbone_ion(cls, name, '[M+H]+')
                assert block.count(b'"[C2H5NO+H]+" "Common"') == int(expected)
                if expected:
                    covered.add(cls)
    assert covered == set(CLASSES)


@pytest.mark.parametrize('name,cls,adduct', [
    ('KetoSPB(d18:0)', 'KetoSPB', '[M+H]+'), ('Cer(m18:0/16:0)', 'Cer', '[M+H]+'),
    ('N,N-dimethylSo(d18:1)', 'N,N-dimethylSo', '[M+H]+'), ('SPB(d18:1)', 'SPB', '[M+Na]+'),
    ('Ac5HexCer(t24:1)', 'Ac5HexCer', '[M+H]+'), ('Cer(34:1)', 'Cer', '[M+H]+')])
def test_structural_exclusions(name, cls, adduct):
    assert not supports_backbone_ion(cls, name, adduct)


@pytest.mark.parametrize('cls', ['GM3', 'SPB', 'LSM', 'CAEP', 'Hex-IPC'])
def test_missing_low_mass_product_has_no_cost_or_gate(tmp_path, cls):
    record, identity = sample_record(cls)
    core = replace(record, fragments=[f for f in record.fragments if f != BACKBONE_ION])
    peaks = [(f.mz, 90) for f in core.fragments if f.mz > 70]
    rows = []
    for index, lib in enumerate((core, record)):
        path = tmp_path/f'fixture{index}.sqlite'
        write_library_index(path, [lib], identity)
        with SphingolipidIdentifier(IdentificationConfig(library_path=path, min_total_score=0)) as app:
            hits = app.identify(record.precursor_mz, peaks)
            assert hits
            rows.append(hits[0])
            if index:
                ion_only = app.identify(record.precursor_mz, [(BACKBONE_ION.mz, 100.)])
                assert not any(r['result_rank_scope']=='main' for r in ion_only)
                matched = app.identify(record.precursor_mz, [*peaks, (BACKBONE_ION.mz, 8.)])[0]
                evidence = json.loads(matched['ms2_evidence_json'])
                ion, = [f for f in evidence['fragments'] if f['name'] == BACKBONE_ION.name]
                assert (ion['scoring_pool'], ion['role'], ion['admission_gate']) == ('other', 'other', False)
                assert BACKBONE_ION.name in matched['matched_fragments']
                path = write_identification_workbook({'annotations':pd.DataFrame([matched])}, tmp_path/'ions.xlsx')
                saved = pd.read_excel(path, sheet_name='annotations').iloc[0]
                assert BACKBONE_ION.name in saved.matched_fragments
                assert any(f['name'] == BACKBONE_ION.name for f in json.loads(saved.ms2_evidence_json)['fragments'])
    for field in ('total_score','hg_score','lcb_score','other_score','matched_name','resolution_level'):
        assert rows[0][field] == rows[1][field]


def test_packaged_positive_msp_selects_its_verified_search_index():
    path = library_path('+')
    with SphingolipidIdentifier(IdentificationConfig(library_path=path.with_suffix('.msp.gz'))) as identifier:
        reader = identifier._searcher('+').library.records
        assert reader.path == path


@pytest.mark.parametrize('name,expected', [
    ('SPB(d18:1)', ('SPB(dx:y)',18,1)), ('Lyso-SM(t18:0)',('LSM(tx:y)',18,0)),
    ('S1P 18:0;O2',('S1P(dx:y)',18,0)), ('SHexSPB(t16:2)',('SHexSPB(tx:y)',16,2)),
    ('HexSPB(m18:0)',('HexSPB(mx:y)',18,0)), ('Cer(d34:1)',(None,None,None))])
def test_single_base_family(name, expected):
    assert _ecn_coordinates(name) == expected


@pytest.mark.parametrize(('observations', 'expected'), [
    ([(18, 8.10)], ['iup_verified']),
    ([(18, 8.101)], ['iup_failed']),
    ([(18, 5.90)], ['iup_verified']),
    ([(18, 5.899)], ['iup_failed']),
    ([(16, 6.95), (18, 6.85)], ['iup_verified', 'iup_verified']),
    ([(16, 6.95), (18, 6.849)], ['iup_failed', 'iup_failed']),
    ([(20, 8.0), (22, 7.899)], ['iup_failed', 'unmodeled']),
    ([(15, 6.0)], ['unmodeled']),
])
def test_short_series_order_boundaries(tmp_path, observations, expected):
    # At C18 the DB0 and DB2 curves predict 8.000 and 6.000 minutes.
    points = [(c, db, .5*c - 1 - db) for db in (0, 2) for c in (16, 18, 20)]
    points.extend((c, 1, rt) for c, rt in observations)
    rows = [dict(source_path='qc.mzML', xcms_peak_id=f'F{i}', polarity='+', adduct='[M+H]+',
                 lipid_name=f'SPB(d{c}:{db})', observed_mz=300+i, apex_rt_min=rt,
                 rank=1, peak_area=100) for i, (c, db, rt) in enumerate(points)]
    path = write_identification_workbook({
        'annotations': pd.DataFrame(rows),
        'input_files': pd.DataFrame({'source_file':['qc.mzML'], 'source_path':['qc.mzML']}),
    }, tmp_path/'order.xlsx')
    review = assess_ecn(load_annotation_source(path), rt_window_min=.35)
    short = review.rows.loc[review.rows.acyl_double_bonds.eq(1)]
    assert short.ecn_status.tolist() == expected
    assert short.rt_verified.tolist() == [status == 'iup_verified' for status in expected]
    assert short.model_id.isna().all() and short.predicted_rt_min.isna().all()
    for row in short.itertuples():
        if row.ecn_status == 'unmodeled':
            assert row.iup_reference == ''
        else:
            assert 'DB=0' in row.iup_reference and 'DB=2' in row.iup_reference


def test_quadratic_equation_in_export(tmp_path):
    rows = [dict(source_path='qc.mzML', xcms_peak_id=str(x), polarity='+', adduct='[M+H]+',
                 lipid_name=f'SPB(d{x}:0)', observed_mz=300+x, rank=1, peak_area=100,
                 apex_rt_min=.2*(x-16)**2+.02*(x-16)+2) for x in (16,17,19,21)]
    source = write_identification_workbook({'annotations':pd.DataFrame(rows), 'input_files':pd.DataFrame(
        {'source_path':['qc.mzML'], 'source_file':['qc.mzML']})}, tmp_path/'quadratic.xlsx')
    tables = annotation_report_tables(assess_ecn(load_annotation_source(source)))
    for sheet in ('identification_table','ecn_review','ecn_models'):
        assert set(tables[sheet]['Fit Type']) == {'Quadratic'}
        assert set(tables[sheet]['Equation']) == {'y = 0.2000x² - 6.3800x + 52.8800'}


def test_two_level_review_and_real_excel_formats(tmp_path):
    source = str(tmp_path/'sample.mzML')
    rows = []
    def add(family, c, db, rt, rank=1, polarity='+', adduct='[M+H]+'):
        name = (f'{family}(d18:1/{c}:{db})' if family=='Cer' else f'{family}(d{c}:{db})')
        rows.append(dict(source_path=source, xcms_peak_id=str(len(rows)+1), polarity=polarity, adduct=adduct,
                         lipid_name=name, observed_mz=600+len(rows), apex_rt_min=rt, rank=rank, peak_area=100))
        return len(rows)-1

    for cls in ('Cer','SPB','S1P'):
        for c in (16,18,20):
            for db in (0,2):
                add(cls,c,db,.5*c-1-db)
    good = add('Cer',16,1,6.8)
    bad = add('Cer',18,1,8.11)
    edge = add('SPB',20,1,9.10)
    missing = add('SPB',22,1,9.5)
    drop1 = add('S1P',16,1,6.9)
    drop2 = add('S1P',18,1,6.79)
    outside = add('Cer',18,0,9,rank=2)
    other_adduct = add('Cer',16,1,6.8,adduct='[M+Na]+')
    other_mode = add('Cer',16,1,6.8,polarity='-',adduct='[M-H]-')
    nofit = [add('Cer',c,3,rt) for c,rt in ((16,5.5),(18,4.5),(20,3.5))]
    path = write_identification_workbook({'annotations':pd.DataFrame(rows), 'input_files':
        pd.DataFrame({'source_path':[source],'source_file':['sample.mzML']})}, tmp_path/'results.xlsx')
    review = assess_ecn(load_annotation_source(path))
    assert len(review.models)==6
    r = review.rows
    assert r.loc[[good,bad,edge,missing,drop1,drop2,outside,other_adduct,other_mode], 'ecn_status'].tolist()==[
        'iup_verified','iup_failed','iup_verified','unmodeled','iup_failed','iup_failed','outside_window','unmodeled','unmodeled']
    assert r.loc[nofit,'ecn_status'].eq('unmodeled').all()
    assert 'DB=0' in r.loc[good,'iup_reference'] and 'DB=2' in r.loc[good,'iup_reference']
    assert 'inversion' in r.loc[drop2,'iup_reference']
    assert r.loc[missing,'iup_reference']==''
    verified = annotation_report_tables(review, verified_only=True)['identification_table']
    assert set(verified.ecn_status)=={'ECN Verified','IUP Verified'}
    out = export_annotation_report(review,tmp_path/'report'/'export.xlsx',exclude_outside=True)
    with pd.ExcelFile(out) as book:
        settings = pd.read_excel(book, 'report_settings').set_index('parameter').value
        assert settings['iup_order_tolerance_min'] == .10
        assert settings['ecn_rt_window_min'] == .20
        kept=pd.read_excel(book,'identification_table')
        assert set(kept.ecn_status) == {'ECN Verified', 'IUP Verified', 'Unmodeled'}
        assert len(kept) == len(rows) - 4
    workbook=load_workbook(out)
    for sheet in ('identification_table','ecn_review','ecn_models'):
        ws=workbook[sheet];keys=[c.value for c in ws[1]]
        assert set(REPORT_FIT_FIELDS)<=set(keys)
        assert not {'IUP Reference', 'iup_reference'}.intersection(keys)
        def cell(row,name): return ws.cell(row,keys.index(name)+1)
        assert cell(2,'Fit Type').value=='Linear'
        assert cell(2,'Equation').value=='y = 0.5000x - 1.0000'
        assert cell(2,'R^2').number_format=='0.0000'
        if sheet=='ecn_models':
            assert all(cell(2,k).value is None for k in REPORT_FIT_FIELDS[3:])
        else:
            assert cell(2,'TheorRT(min)').value==pytest.approx(7)
            for field, fmt in [('TheorRT(min)','0.000'),('ΔRT(min)','0.000'),('δRT(%)','0.00')]:
                assert cell(2,field).number_format==fmt
            for i in range(2,ws.max_row+1):
                if cell(i,'Fit Type').value=='Unmodeled':
                    assert all(cell(i,k).value is None for k in REPORT_FIT_FIELDS[1:6])
        if sheet=='ecn_review':
            positions = {cell(i, 'annotation_excel_row').value - 2: i for i in range(2, ws.max_row+1)}
            assert cell(positions[outside], 'δRT(%)').value == pytest.approx(12.5)
            assert cell(positions[good], 'ecn_status').value == 'IUP Verified'
            assert cell(positions[bad], 'ecn_status').value == cell(positions[missing], 'ecn_status').value == 'Unmodeled'
    workbook.close()
