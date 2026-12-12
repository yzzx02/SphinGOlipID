import pytest

from sphingolipid_toolkit.engine import IdentificationConfig, SphingolipidIdentifier
from sphingolipid_toolkit._vendor.lipidgate.ms2.models import ExperimentalSpectrum, normalize_peaks


CONFIG = IdentificationConfig(fragment_ppm=None, fragment_da=.30)


def find_reference(engine, name, adduct, mz):
    reference, = [record for record in engine._searcher('+').find_candidates(mz)
                  if record.lipid_name == name and record.adduct == adduct]
    return reference


def identify_reference(engine, reference, ions, charge):
    masses = {fragment.name: fragment.mz for fragment in reference.fragments}
    return [row for row in engine.identify(reference.precursor_mz, [(masses[n], i) for n, i in ions],
                                            precursor_charge=charge)
            if row['matched_name'] == reference.lipid_name and row['adduct'] == reference.adduct]


@pytest.mark.parametrize(('name', 'mz'), [('Cer(t30:0)', 482.45677), ('Cer(t36:0)', 566.55067)])
def test_dehydrated_ceramide_requires_backbone_and_two_lcb_products(name, mz):
    with SphingolipidIdentifier(CONFIG) as engine:
        reference = find_reference(engine, name, '[M+H-H2O]+', mz)
        search = engine._searcher('+')
        masses = {f.name: f.mz for f in reference.fragments}

        def evaluate(ions):
            peaks = normalize_peaks([(masses[label], intensity) for label, intensity in ions])
            spectrum = ExperimentalSpectrum('diagnostics', reference.precursor_mz, 0., '+', peaks, precursor_charge=1)
            return search._score_sphingo_candidate(spectrum, reference)

        evidence = [('LCB-H2O', 100.), ('LCB-2H2O', 1.), ('M+H-3H2O', 40.), ('M+H-2H2O', 100.)]
        candidate = evaluate(evidence)
        assert candidate.resolution_level == 'species_level'
        assert candidate.passed_required_gates
        assert candidate.pool_scores['hg'].pool_score == 0
        assert not evaluate([evidence[0], ('LCB-2H2O', .99), *evidence[2:]]).passed_required_gates
        assert not evaluate([*evidence[:2], evidence[3]]).passed_required_gates
        complete = [(label, 100.) for label in masses if label != reference.adduct]
        assert identify_reference(engine, reference, complete, 1)
        assert not identify_reference(engine, reference, complete, 2)


@pytest.mark.parametrize(('name', 'adduct', 'mz', 'products'), [
    ('GD2(d38:1)', '[M+2H]2+', 852.48255, ('Z0', 'B1alpha', 'Z1')),
    ('GD1-OAc(d38:1)', '[M+2H]2+', 954.51424, ('Z0', 'B-NeuAc', 'B-HexHexNAc', 'B-NeuAcOAc-H2O')),
    ('GD1-OAc(d38:1)', '[M+H+NH4]2+', 963.02751, ('Y0', 'B-NeuAc', 'B-HexHexNAc', 'B-NeuAc2OAc-H2O')),
    ('GT1-OAc(d36:1)', '[M+2H]2+', 1086.04630, ('Y0', 'B-NeuAc', 'B-HexHexNAcNeuAc', 'B-NeuAcOAc-H2O')),
    ('GT1-OAc(d38:1)', '[M+2H]2+', 1100.06195, ('Z0', 'B-NeuAc', 'B-HexHexNAcNeuAc', 'B-NeuAcOAc')),
    ('GQ1(d38:1)', '[M+2H]2+', 1224.60438, ('Z0', 'B-NeuAc', 'B-HexHexNAcNeuAc', 'Z-Cer+Hex2')),
])
def test_reviewed_acidic_adducts_require_independent_diagnostic_products(name, adduct, mz, products):
    with SphingolipidIdentifier(CONFIG) as engine:
        reference = find_reference(engine, name, adduct, mz)
        evidence = [(name, 100.) for name in products]
        row, = identify_reference(engine, reference, evidence, 2)
        assert row['resolution_level'] == 'species_level'
        assert row['passed_required_gates']
        assert row['lcb_score'] == 0
        assert not identify_reference(engine, reference, evidence[:-1], 2)
        assert not identify_reference(engine, reference, evidence, 1)
