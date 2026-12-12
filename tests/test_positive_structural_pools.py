import json
import re
from pathlib import Path
from dataclasses import replace

import pytest
from sphingolipid_toolkit.engine import IdentificationConfig, SphingolipidIdentifier
from sphingolipid_toolkit.acidic_scoring import normalize_acidic_weights
from sphingolipid_toolkit._vendor.lipidgate.ms2 import indexed_library
from sphingolipid_toolkit._vendor.lipidgate.ms2.indexed_library import IndexedLibrary, write_library_index
from sphingolipid_toolkit._vendor.lipidgate.ms2.library import LIBRARY_CACHE_VERSION, normalize_imported_record
from sphingolipid_toolkit._vendor.lipidgate.ms2.provenance import code_fingerprint

BANK = Path(__file__).resolve().parents[1] / 'src/sphingolipid_toolkit/data/ms2/sphingolipid_positive.sqlite'

def specimen(cls, adduct, name, mz):
    library = IndexedLibrary(BANK, allowed_class_keys=[re.sub(r'[^A-Z0-9]','',cls.upper())],
                             allowed_adducts=[adduct], mz_min=mz-.002, mz_max=mz+.002)
    try:
        return normalize_imported_record(next(r for r in library if r.lipid_chain_name == name))
    finally:
        library.close()


def test_ketosphinganine_uses_four_ions_and_requires_formaldehyde_loss(tmp_path):
    record = specimen('KetoSPB', '[M+H]+', 'KetoSPB(d18:0)', 300.2897)
    support = [(282.2791, 80.), (254.2842, 60.), (300.2897, 100.)]
    excluded = [(60.0444, 80.), (252.2686, 60.), (264.2686, 70.), (254.2478, 80.)]
    with identify_one(tmp_path, record, {'KetoSPB': (70, 30)}) as app:
        for core in ([], [(270.2791, .99)]):
            assert not app.identify(300.2897, support + excluded + core)
        row, = app.identify(300.2897, support + excluded + [(270.2791, 100.)])
        assert row['matched_name'] == 'KetoSPB(m18:0)'
        assert row['resolution_level'] == 'species_level'
        assert (row['lcb_score'], row['other_score'], row['hg_score']) == pytest.approx((70., 30., 0.))
        ev = json.loads(row['ms2_evidence_json'])
        assert [(round(f['theoretical_mz'], 4), f['scoring_pool'], f['admission_gate'])
                for f in ev['fragments']] == [(254.2842, 'other', False), (270.2791, 'lcb', True),
                                              (282.2791, 'other', False), (300.2897, 'other', False)]
        assert all(f['contributes_to_score'] for f in ev['fragments'])
        core, = app.identify(300.2897, excluded + [(270.2791, 100.)])
        assert core['other_score'] == 0 and core['matched_fragment_count'] == 1
        weak, = app.identify(300.2897, [(270.2791, 1.), (100., 100.)])
        assert weak['lcb_score'] == pytest.approx(7.)
    bad = replace(record, lipid_chain_name='KetoSPB(m18:1)', lipid_name='KetoSPB(m18:1)')
    with identify_one(tmp_path, bad) as app:
        assert not app.identify(300.2897, support + [(270.2791, 100.)])


def test_tied_gm1_candidates_export_the_pool_of_the_actual_fragment():
    # Observed GM1 example. Several records share its total composition.
    peaks = [(186.0758, 19.88), (204.0875, 20.33), (292.0973, 8.85),
             (366.1381, 100.), (548.5424, 21.53), (710.5936, 15.21),
             (728.6091, 14.32), (1255.7768, 1.29), (1546.8737, .63)]
    with SphingolipidIdentifier() as app:
        rows = app.identify(1546.88298, peaks, precursor_charge=1)
    row = next(r for r in rows if r['matched_name'] == 'GM1(d36:1)')
    assert (row['hg_score'], row['lcb_score'], row['other_score']) == (60., 0., 20.)
    fragments = json.loads(row['ms2_evidence_json'])['fragments']
    credited = {f['observed_mz'] for f in fragments if f['scoring_pool'] == 'other' and f['contributes_to_score']}
    assert credited == {186.0758, 204.0875, 728.6091}
    assert next(f['scoring_pool'] for f in fragments if f['name'] == 'B-NeuAc') == 'hg'


def test_hex2cer_index_lookup_and_both_reporting_levels():
    from sphingolipid_toolkit.acidic_scoring import AcidicSearcher
    from sphingolipid_toolkit.engine import compatible_frame
    from sphingolipid_toolkit.library_catalog import iter_reference_names, reference_aliases_for_class

    search = AcidicSearcher(BANK, acidic_weights={}, allowed_classes=('Hex2Cer',))
    try:
        assert len(search.library) == 3252
        assert 'LacCer' not in search.available_classes and 'Hex2Cer' in search.available_classes
        record, = search.find_candidates(776.5155)
        assert (record.lipid_name, record.lipid_chain_name) == ('Hex2Cer(d28:2)', 'Hex2Cer(d14:1/14:1)')
    finally:
        search.close()
    with SphingolipidIdentifier() as app:
        for fragments, name, score in [
            (record.fragments, record.lipid_chain_name, 100.),
            ([f for f in record.fragments if f.fragment_type == 'Diagnostic_HG'], record.lipid_name, 60.),
        ]:
            rows = app.identify(record.precursor_mz, [(f.mz, 100.) for f in fragments])
            row, = [r for r in rows if r['matched_name'] == name]
            assert row['compound_class'] == 'Hex2Cer' and row['total_score'] == score
            output = compatible_frame([row]).iloc[0]
            assert output['lipid_name'] == output['注释'] == name
            assert output['母离子'] == record.lipid_name
            assert 'LacCer' not in row['reference_class_aliases']
    assert normalize_acidic_weights({'LacCer': (50, 25, 25)}) == normalize_acidic_weights({'Hex2Cer': (50, 25, 25)})
    assert reference_aliases_for_class('LacCer') == reference_aliases_for_class('Hex2Cer')
    refs = [r['reference_name'] for r in iter_reference_names() if r['canonical_class'] == 'Hex2Cer']
    assert 'Hex2Cer(m14:0)' in refs and len(refs) == 3717
    assert not any(n.startswith('LacCer') for n in refs)


def test_mixed_index_names_are_normalized_independently(tmp_path):
    record = specimen('LacCer', '[M+H]+', 'LacCer(d14:1/14:1)', 776.5155)
    mixed = replace(record, compound_class='Hex2Cer', lipid_name='lAcCeR(d28:2)')
    with identify_one(tmp_path, mixed) as app:
        found, = app._searcher('+').find_candidates(mixed.precursor_mz)
        assert (found.lipid_name, found.lipid_chain_name) == ('Hex2Cer(d28:2)', 'Hex2Cer(d14:1/14:1)')
        row, = app.identify(mixed.precursor_mz, [(f.mz, 100.) for f in mixed.fragments])
        assert row['matched_name'] == found.lipid_chain_name
        assert row['library_species_name'] == found.lipid_name

def identify_one(tmp_path, record, weights=None, **settings):
    path = tmp_path / 'positive.sqlite'
    write_library_index(path, [replace(record,record_id=0)], {
        'version': LIBRARY_CACHE_VERSION, 'rules_sha256': code_fingerprint(Path(indexed_library.__file__).parent)})
    return SphingolipidIdentifier(IdentificationConfig(
        library_path=path, min_total_score=0, acidic_weights=weights or {}, **settings))


@pytest.mark.parametrize('preannotated', [False, True])
def test_protonated_m_cer_ch2o_losses_only_support_other(tmp_path, preannotated):
    r = specimen('Cer', '[M+H]+', 'Cer(m18:2/22:0)', 604.6027)
    src = {f.name: f.mz for f in r.fragments}
    gate = [(src['LCB-H2O'], 100.), (src['LCB'], 12.)]
    targets = {'LCB-CH2O': 252.26858, 'M+H-CH2O': 574.59214}
    if preannotated:
        lcb = next(f for f in r.fragments if f.name == 'LCB')
        r = replace(r, fragments=[*r.fragments, *(replace(lcb, mz=mz, name=name) for name, mz in targets.items())])
    with identify_one(tmp_path, r, fragment_da=None, fragment_ppm=20) as app:
        assert not app.identify(r.precursor_mz, [(mz, 100.) for mz in targets.values()] + gate[:1])
        baseline, = app.identify(r.precursor_mz, gate)
        for name, mass in targets.items():
            for intensity, error_ppm, eligible in ((.5, 0, False), (.51, 19, True), (30., 21, False)):
                rows = app.identify(r.precursor_mz, gate + [(mass * (1 + error_ppm * 1e-6), intensity)])
                row, = rows
                evidence = json.loads(row['ms2_evidence_json'])
                f, = [f for f in evidence['fragments'] if f['name'] == name]
                assert f['theoretical_mz'] == pytest.approx(mass, abs=.00002)
                assert (f['role'], f['scoring_pool'], f['contributes_to_score']) == ('other', 'other', eligible)
                assert (f['observed_mz'] is not None) == eligible
                assert row['lcb_score'] == baseline['lcb_score']
                assert (row['other_score'] > baseline['other_score']) == eligible
        both, = app.identify(r.precursor_mz, gate + [(mz, 30.) for mz in targets.values()])
        assert both['other_score'] == 40. and both['total_score'] == 100.


def test_d_series_cer_keeps_its_original_channels(tmp_path):
    r = specimen('Cer', '[M+H]+', 'Cer(d18:1/16:0)', 538.5194)
    with identify_one(tmp_path, r) as app:
        row, = app.identify(r.precursor_mz, [(f.mz, 100.) for f in r.fragments])
    assert {f['name'] for f in json.loads(row['ms2_evidence_json'])['fragments']} == {f.name for f in r.fragments}

def test_lysosphingomyelin_channels_and_distinct_peaks(tmp_path):
    r = specimen('LSM','[M+H]+','LSM(d18:1)',465.3452)
    mz = {f.name:f.mz for f in r.fragments}
    expected = {'[C5H15NO4P]+':'hg','[C2H6O4P]+':'hg','LCB-H2O':'lcb','LCB-2H2O':'lcb',
                'M+H-H2O':'other','M+H-trimethylamine(-59)':'other','[C5H12N]+':'other','[C5H14NO]+':'other'}
    assert set(mz)==set(expected)
    assert [mz[k] for k in ('[C2H6O4P]+','[C5H14NO]+','[C5H12N]+','M+H-H2O')]==pytest.approx([124.9998,104.1070,86.0964,447.3346],abs=.00015)
    with identify_one(tmp_path,r) as app:
        assert app.identify(r.precursor_mz, [(mz['[C2H6O4P]+'],100.),(mz['LCB-2H2O'],30.)])==[]
        gate=[(mz['[C5H15NO4P]+'],100.),(mz['LCB-2H2O'],1.)]
        row,=app.identify(r.precursor_mz,gate+[(mz['[C5H14NO]+'],.5)])
        assert row['fah_score']==row['other_score']==0 and row['lcb_score']>0
        row,=app.identify(r.precursor_mz,[(m,100.) for m in mz.values()])
        ev=json.loads(row['ms2_evidence_json'])
        assert (row['hg_score'],row['lcb_score'],row['other_score'],row['fah_score'],row['final_score'])==(60.,20.,20.,0.,100.)
        assert {x['name']:x['scoring_pool'] for x in ev['fragments']}==expected
        assert len({f['observed_mz'] for f in ev['fragments'] if f['contributes_to_score']})==5

@pytest.mark.parametrize(('cls','add','name','prec'),[
    ('Hex-IPC','[M+H]+','Hex-IPC(d14:0/14:1)',858.49745),
    ('GD1a','[M+2NH4]2+','GD1a(d18:1/16:0)',922.5042), ('GD1b','[M+2NH4]2+','GD1b(d18:1/16:0)',922.5042),
    ('GT1b','[M+2NH4]2+','GT1b(d18:1/16:0)',1068.0519), ('GQ1b','[M+2NH4]2+','GQ1b(d18:1/16:0)',1213.5996),
    ('Gb4','[M+H]+','Gb4(d18:1/16:0)',1227.7572),
    ('Cer1P','[M+H]+','Cer1P(d18:1/16:0)',618.4857)])
def test_positive_chain_products_do_not_score_in_fah(tmp_path,cls,add,name,prec):
    r=specimen(cls,add,name,prec)
    with identify_one(tmp_path,r,{cls:(55,30,15)}) as app:
        row,=app.identify(r.precursor_mz,[(f.mz,100.) for f in r.fragments])
        ev=json.loads(row['ms2_evidence_json'])
        assert ev['score_profile']['weights_pct']==pytest.approx({'hg':55,'lcb':30,'other':15})
        assert (row['hg_score'],row['lcb_score'],row['fah_score'])==pytest.approx((55,30,0))
        for f in ev['fragments']:
            if f['name'].startswith(('LCB-','Ceramide fragment')):
                assert (f['scoring_pool'],f['role'])==('lcb','chain')
            if f['name'].startswith('Reference-HG-'):
                original, = [ion for ion in r.fragments if ion.mz == f['theoretical_mz']
                             and ion.name.removeprefix('Aux ') == f['name']]
                assert f['scoring_pool'] == ('other' if original.name.startswith('Aux ') else 'hg')


@pytest.mark.parametrize(('cls', 'headgroup_masses'), [
    ('GD1a', (657.23489, 639.22432)),
    ('GD1b', (583.19811, 565.18754)),
])
def test_diammoniated_gd1_uses_alternative_diagnostic_headgroup_ions(tmp_path, cls, headgroup_masses):
    record = specimen(cls, '[M+2NH4]2+', f'{cls}(d18:1/16:0)', 922.5042)
    headgroup = [f for f in record.fragments if f.fragment_type == 'Diagnostic_HG']
    assert sorted(f.mz for f in headgroup) == pytest.approx(sorted(headgroup_masses), abs=.00001)
    lcb = next(f.mz for f in record.fragments if f.name == 'LCB-2H2O')
    with identify_one(tmp_path, record, fragment_da=None, fragment_ppm=50) as app:
        assert not app.identify(record.precursor_mz, [(366.1400, 100.), (lcb, 30.)], precursor_charge=2)
        for ion in headgroup:
            row, = app.identify(record.precursor_mz, [(ion.mz, 100.), (lcb, 30.)], precursor_charge=2)
            assert row['compound_class'] == cls
            evidence = json.loads(row['ms2_evidence_json'])
            matches = {f['name']: f['scoring_pool'] for f in evidence['fragments']}
            assert matches[ion.name] == 'hg'
            assert matches['LCB-2H2O'] == 'lcb'
        peak = (headgroup[0].mz, 100.)
        species, = app.identify(record.precursor_mz, [peak, (lcb, .99)], precursor_charge=2)
        chain, = app.identify(record.precursor_mz, [peak, (lcb, 1.)], precursor_charge=2)
        assert species['resolution_level'] == 'species_level' and species['lcb_score'] == 0.
        assert chain['resolution_level'] == 'chain_level' and chain['lcb_score'] > 0.


def test_curated_double_protonated_gm3_matches_native_pons_spectrum(tmp_path):
    record = specimen('GM3', '[M+2H]2+', 'GM3(d18:1/16:0)', 577.36386)
    assert record.formula == 'C57H104N2O21'
    assert record.precursor_mz == pytest.approx(577.36385565)
    # GlycoPOST GPST000446, NCI72_Pons_1uL, MS/MS scan 2182996.
    peaks = [(274.09425088, 100.), (520.52692261, 31.7453), (264.27804907, 35.2006)]
    with identify_one(tmp_path, record, precursor_ppm=25, fragment_da=None, fragment_ppm=50) as app:
        row, = app.identify(577.36666888, peaks, precursor_charge=2)
        assert row['resolution_level'] == 'chain_level'
        assert row['result_rank'] == 1 and row['passed_required_gates']
        assert not app.identify(577.36666888, peaks, precursor_charge=1)
        for missing in range(len(peaks)):
            retained = [peak for i, peak in enumerate(peaks) if i != missing]
            assert not app.identify(577.36666888, retained, precursor_charge=2)

@pytest.mark.parametrize(('adduct','prec'),[('[M+H]+',460.3091),('[M+NH4]+',477.3357)])
def test_sulfonolipid_acyl_loss_and_headgroup_weights(tmp_path,adduct,prec):
    r=specimen('SL',adduct,'SL(m10:1/14:1)',prec)
    with identify_one(tmp_path,r,{'SL':(50,35,15)}) as app:
        row,=app.identify(r.precursor_mz,[(f.mz,100.) for f in r.fragments])
        ev=json.loads(row['ms2_evidence_json'])
        assert ev['score_profile']['weights_pct']=={'fah':50,'hg':35,'other':15}
        assert (row['fah_score'],row['hg_score'],row['lcb_score'])==(50,35,0)

@pytest.mark.parametrize('cls,name,precursor', [
    ('CAEP', 'CAEP(d18:3/16:0)', 641.5017), ('PG-Cer', 'PG-Cer(d18:2/16:0)', 690.5068)])
def test_phosphoceramide_chain_requires_an_independent_lcb_product(tmp_path, cls, name, precursor):
    r=specimen(cls,'[M+H]+',name,precursor)
    mz={f.name:f.mz for f in r.fragments}
    head=[(mz[n],100.) for n in ('HG-phosphonate','M+H-head') if n in mz]
    with identify_one(tmp_path,r) as app:
        for peaks in (head, head+[(mz['LCB-2H2O'],.99)]):
            row,=app.identify(r.precursor_mz,peaks)
            assert row['resolution_level']=='species_level' and '/' not in row['matched_name']
            assert row['lcb_score']==0
        assert app.identify(r.precursor_mz,[(mz['LCB-2H2O'],100.)])==[]
        row,=app.identify(r.precursor_mz,head+[(mz['LCB-2H2O'],1.)])
        assert row['resolution_level']=='chain_level' and row['lcb_score']>0
        assert json.loads(row['ms2_evidence_json'])['score_profile']['weights_pct']=={'hg':60,'lcb':20,'other':20}


@pytest.mark.parametrize('cls,precursor', [('CAEP',471.2982),('PG-Cer',518.2877)])
def test_sum_phosphoceramide_uses_the_same_profile(tmp_path, cls, precursor):
    record=specimen(cls,'[M+H]+',f'{cls}(d22:4)',precursor)
    with identify_one(tmp_path,record) as app:
        row,=app.identify(record.precursor_mz,[(f.mz,100.) for f in record.fragments])
    assert row['resolution_level']=='species_level' and row['lcb_score']==0
    assert json.loads(row['ms2_evidence_json'])['score_profile']['weights_pct']=={'hg':60,'lcb':20,'other':20}
    assert normalize_acidic_weights({cls:(70,30),f'{cls} (chain)':(50,25,25)})=={cls:(50,25,25)}

def test_old_two_pool_overrides_preserve_explicit_weights_and_adduct_scope():
    assert normalize_acidic_weights({'SM':(80,20)})=={'SM':(80,0,20),'SM [M+Na]+':(80,20)}
    normalized = normalize_acidic_weights({'SM':(80,20),'SM [M+Na]+':(70,30)})
    assert normalized['SM']==(80,0,20)
    assert normalized['SM [M+Na]+']==pytest.approx((70,30))

