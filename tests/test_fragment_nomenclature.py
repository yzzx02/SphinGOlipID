import gzip
import hashlib
import json

import pandas as pd

from sphingolipid_toolkit.engine import SphingolipidIdentifier, compatible_frame
from sphingolipid_toolkit.fragment_nomenclature import fragment_name
from sphingolipid_toolkit.peak_review import _matched_ions
from sphingolipid_toolkit.result_writer import copy_identification_bundle, write_identification_workbook


def test_library_results_and_external_evidence_share_canonical_gm3_ions(tmp_path):
    with SphingolipidIdentifier() as app:
        ref = next(r for r in app.find_candidates(1181.7517, display=True) if r.lipid_chain_name == 'GM3(d18:1/18:0)'
                   and r.adduct == '[M+H]+')
        names = {f.name for f in ref.fragments}
        assert {'Z0 · −Neu5Ac−2Hex−H2O', 'Y1 · −Neu5Ac−Hex', 'Z2 · −Neu5Ac−H2O'} <= names
        hits = app.identify(ref.precursor_mz, [(f.mz, 100.) for f in ref.fragments], precursor_charge=1)
    row = next(r for r in hits if r['matched_name'] == ref.lipid_chain_name)
    assert 'Z0 · −Neu5Ac−2Hex−H2O' in row['matched_fragments']
    assert 'Aux ' not in row['ms2_evidence_json'] and 'C11H17NO8' not in row['ms2_evidence_json']
    ions = json.loads(row['ms2_evidence_json'])['fragments']
    assert names <= {f['name'] for f in ions}
    assert next(f['scoring_pool'] for f in ions if f['name'] == 'Y1 · −Neu5Ac−Hex') == 'other'
    frame = compatible_frame([row])
    p = write_identification_workbook({'annotations': frame}, tmp_path/'GM3.xlsx', external_evidence=True)
    saved = pd.read_excel(p).iloc[0]
    assert {ion.name for ion in _matched_ions(saved, tmp_path)} == set(frame.at[0, '碎片'])
    key = json.loads(saved.ms2_evidence_json)['external_evidence_sha256']
    with gzip.open(tmp_path/saved.evidence_file, 'rt', encoding='utf-8') as handle:
        raw = json.load(handle)[key]
    assert hashlib.sha256(raw.encode()).hexdigest() == key and raw == row['ms2_evidence_json']


def test_gm3_diagnostic_label_uses_the_measured_peak():
    import numpy as np
    from matplotlib.figure import Figure
    from sphingolipid_toolkit.peak_review import MatchedIon, _label_spectrum

    axis = Figure().subplots()
    mass = np.array([292.1006, 548.5393, 710.5888, 872.6492, 1163.7332])
    rel = np.array([10.8, 100., 64., 22., 38.6])
    matches = [MatchedIon(m, i, name, pool) for m, i, name, pool in zip(
        mass, rel, ['[Neu5Ac+H-H2O]+', 'Z0', 'Z1', 'Z2', 'M+H-H2O'], ['HG', 'HG', 'HG', 'Other', 'Other'])]
    _label_spectrum(axis, matches, mass, rel, 100., 1400., '[Neu5Ac+H-H2O]+')
    assert '292.1006' in {t.get_text() for t in axis.texts}


def test_canonical_library_round_trip_preserves_gm3_gate(tmp_path):
    from dataclasses import replace
    from pathlib import Path
    from sphingolipid_toolkit.engine import IdentificationConfig
    from sphingolipid_toolkit._vendor.lipidgate.ms2 import indexed_library
    from sphingolipid_toolkit._vendor.lipidgate.ms2.library import LIBRARY_CACHE_VERSION
    from sphingolipid_toolkit._vendor.lipidgate.ms2.provenance import code_fingerprint

    with SphingolipidIdentifier() as app:
        r = next(r for r in app.find_candidates(1181.7517, display=True) if r.lipid_chain_name == 'GM3(d18:1/18:0)'
                 and r.adduct == '[M+H]+')
        ions = [(f.mz, 100.) for f in r.fragments if f.name.startswith(('Z0 ·', 'Z1 ·', 'LCB-2H2O'))]
        original = next(x for x in app.identify(r.precursor_mz, ions) if x['matched_name'] == r.lipid_chain_name)
    bank = tmp_path/'canonical.sqlite'
    indexed_library.write_library_index(bank, [replace(r, record_id=0)], {
        'version': LIBRARY_CACHE_VERSION, 'rules_sha256': code_fingerprint(Path(indexed_library.__file__).parent)})
    with SphingolipidIdentifier(IdentificationConfig(library_path=bank)) as app:
        row, = app.identify(r.precursor_mz, ions)
    for field in ('matched_name','total_score','hg_score','lcb_score','other_score','matched_fragments'):
        assert row[field] == original[field]
    assert json.loads(row['ms2_evidence_json'])['hg_admission']['matched_channels'] == 2


def test_export_rekeys_legacy_sidecars_without_changing_original(tmp_path):
    raw = json.dumps({'fragments': [{'name': 'Aux M+H-C11H17NO8-1Hex', 'observed_mz': 728.60,
                                      'intensity': 20., 'scoring_pool': 'other'}]})
    key = hashlib.sha256(raw.encode()).hexdigest()
    legacy = tmp_path/'old.json.gz'
    legacy.write_bytes(gzip.compress(json.dumps({key:raw}).encode()))
    data = pd.DataFrame([dict(compound_class='GM3', adduct='[M+H]+', evidence_file=legacy.name,
                              evidence_sha256=key, ms2_evidence_json=json.dumps({'external_evidence_sha256':key}),
                              matched_fragments='728.6000 Aux M+H-C11H17NO8-1Hex', 碎片="['Aux M+H-C11H17NO8-1Hex']")])
    src = tmp_path/'legacy.xlsx'
    with pd.ExcelWriter(src) as writer:
        for sheet in ('annotations','spectrum_matches'):
            data.to_excel(writer,sheet_name=sheet,index=False)
        pd.DataFrame({'evidence_file': [legacy.name]}).to_excel(writer,sheet_name='original_files',index=False)
    out = copy_identification_bundle(src, tmp_path/'new'/'GM3.xlsx')
    for sheet in ('annotations','spectrum_matches'):
        row = pd.read_excel(out,sheet_name=sheet).iloc[0]
        assert row.evidence_sha256 != key
        assert json.loads(row.ms2_evidence_json)['external_evidence_sha256'] == row.evidence_sha256
        with gzip.open(out.parent/row.evidence_file,'rt',encoding='utf-8') as f:
            text = json.load(f)[row.evidence_sha256]
        assert hashlib.sha256(text.encode()).hexdigest() == row.evidence_sha256
        assert json.loads(text)['fragments'][0]['name'] == 'Y1 · −Neu5Ac−Hex'
        assert 'Y1 · −Neu5Ac−Hex' in row['碎片'] and row.matched_fragments == '728.6000 Y1 · −Neu5Ac−Hex'
    assert pd.read_excel(src).at[0,'evidence_sha256'] == key
    assert (out.parent/legacy.name).read_bytes() == legacy.read_bytes()
    assert json.loads(gzip.decompress(legacy.read_bytes()))[key] == raw
    assert fragment_name('Aux Y1', 'GM1', '[M+H]+') == 'Y1'
    assert fragment_name('M+H-C11H17NO8-1Hex', 'GM2', '[M+H]+') == 'M+H-Neu5Ac-1Hex'
