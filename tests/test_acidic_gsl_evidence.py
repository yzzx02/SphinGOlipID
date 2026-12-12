import json
import pytest

from sphingolipid_toolkit.engine import IdentificationConfig, SphingolipidIdentifier


CONFIG = IdentificationConfig(fragment_ppm=None, fragment_da=.30)


@pytest.mark.parametrize(
    ('name', 'adduct', 'mz', 'charge', 'core_names'),
    [
        ('GD2(d36:0)', '[M+2H]2+', 839.47473, 2, ('Y0', 'Y1', 'B1alpha')),
        ('GD2(d36:1)', '[M+2H]2+', 838.46690, 2, ('Z0', 'Z2beta', 'B1alpha')),
        ('SHexCer(t43:0)', '[M+H-H2O]+', 906.66986, 1,
         ('M+H-H2O-H2SO4', 'M+H-H2O-H2SO4-C6H10O5')),
    ],
)
def test_bundled_acidic_adducts_report_only_supported_totals(name, adduct, mz, charge, core_names):
    with SphingolipidIdentifier(CONFIG) as engine:
        reference, = [r for r in engine._searcher('+').find_candidates(mz)
                      if r.lipid_name == name and r.adduct == adduct]
        by_name = {f.name: f.mz for f in reference.fragments}
        peaks = [(by_name[n], 100.) for n in core_names]

        def matching(ions, precursor_charge=charge):
            return [r for r in engine.identify(reference.precursor_mz, ions, precursor_charge=precursor_charge)
                    if r['matched_name'] == name and r['adduct'] == adduct]

        result, = matching(peaks)
        assert result['resolution_level'] == 'species_level'
        assert result['passed_required_gates']
        assert not matching(peaks[:-1])
        assert not matching(peaks, 1 if charge == 2 else 2)


def test_protonated_gm2_distinguishes_neuac_from_lcb():
    with SphingolipidIdentifier(CONFIG) as engine:
        measured = [(292.0854, 35.7), (292.1348, 44.5), (548.5498, 79.1),
                    (657.2522, 61.1), (1075.7129, 60.6), (1366.8047, 100.)]
        results = engine.identify(1384.82892254, measured, precursor_charge=1)
        positive = [r for r in results if r['compound_class'] == 'GM2' and r['adduct'] == '[M+H]+']
        assert positive
        for row in positive:
            assert row['matched_name'] == 'GM2(d36:1)'
            assert row['resolution_level'] == 'species_level'
            assert row['lcb_score'] == 0
            evidence = json.loads(row['ms2_evidence_json'])
            assert evidence['hg_admission']['library_channels'] == 6
            assert evidence['hg_admission']['required_channels'] == 3
        assert not any(r['compound_class'] == 'GM2'
                       for r in engine.identify(1384.82892254, measured[:3], precursor_charge=1))
