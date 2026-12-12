"""Scientific record, MSP serialization and scoring regressions."""

from contextlib import closing
from dataclasses import replace
import gzip
import json

import pytest

from sphingolipid_toolkit import annotation_report as report
from sphingolipid_toolkit.backbone_support import BACKBONE_ION
from sphingolipid_toolkit.engine import SphingolipidIdentifier, library_path
from sphingolipid_toolkit.fragment_nomenclature import (
    indexed_rule_record,
    named_library_record,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.indexed_library import IndexedLibrary
from sphingolipid_toolkit._vendor.lipidgate.ms2.library import load_standard_msp
from sphingolipid_toolkit._vendor.lipidgate.ms2.models import (
    ExperimentalSpectrum,
    normalize_peaks,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_pe_cer import PositivePECer
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_complex_ceramide import (
    from_name,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.search import LipidMS2Searcher


@pytest.fixture(scope="module")
def app():
    with SphingolipidIdentifier() as engine:
        yield engine


def record(app, mz, rid, mode="+"):
    return next(r for r in app.find_candidates(mz, polarity=mode) if r.record_id == rid)


@pytest.mark.parametrize("mode,number", [("+", 753576), ("-", 348895)])
def test_mass_ordered_msp_roundtrip_with_default_parser(tmp_path, mode, number):
    source = library_path(mode)
    with closing(IndexedLibrary(source)) as bank:
        assert len(bank) == number
        raw = source.with_suffix(".msp.gz")
        with gzip.open(raw, "rb") as fp:
            part = fp.read(65536).split(b"\n\n")[:12]
        path = tmp_path / "plain.msp"
        path.write_bytes(b"\n\n".join(part) + b"\n\n")
        assert (
            load_standard_msp(path)
            == bank[:12]
            == load_standard_msp(path, normalize=False)
        )
        assert all(r.formula and r.formula != "H2O" for r in bank[:12])


@pytest.mark.parametrize(
    "mz,rid,expected",
    [
        (684.65005131, 1798869, "C42H85NO5"),
        (298.27405584, 1798870, "C18H35NO2"),
        (709.4915, 113692, "C39H69N2O7P"),
        (302.23258, 1815089, "C16H31NO4"),
    ],
)
def test_formula_from_backbone_and_acyls(app, mz, rid, expected):
    assert record(app, mz, rid).formula == expected


def test_mipc_and_phosphate_product(app):
    pos = record(app, 944.606999, 186214)
    neg = record(app, 942.592446, 193165, "-")
    assert pos.formula == neg.formula == "C46H90NO16P"
    assert pos.precursor_mz - neg.precursor_mz == pytest.approx(2.0145529, abs=1e-7)
    assert next(
        f.mz for f in neg.fragments if f.name == "[C12H20O13P]-"
    ) == pytest.approx(403.064701, abs=0.0001)
    assert next(f.mz for f in pos.fragments if f.name == "M-Hex+H") == pytest.approx(
        pos.precursor_mz - 162.052824, abs=0.00015
    )


def test_negative_ahexcer_independent_channels(app):
    r = record(app, 910.6625, 76423, "-")
    names = [f.name for f in r.fragments]
    assert "[Cer-H]-" in names and not any("LCB" in n for n in names)
    assert not app.identify(
        r.precursor_mz, [(225.186, 100), (638.4637, 100), (864.657, 100)], polarity="-"
    )
    s = app._searcher("-")
    for absent in (None, 225.1860, 638.4637, 494.4215):
        peaks = normalize_peaks(
            [(mz, 100) for mz in (225.1860, 638.4637, 494.4215) if mz != absent]
        )
        score = s._score_sphingo_candidate(
            ExperimentalSpectrum("a", r.precursor_mz, 1.0, "-", peaks), r
        )
        assert score.passed_required_gates == (absent is None)
        assert score.pool_scores["other"].matched_count == 0


@pytest.mark.parametrize("mz,rid", [(445.2109, 316260), (564.2215, 343769)])
def test_hydroxyl_distribution(app, mz, rid):
    r = record(app, mz, rid, "-")
    assert r.lipid_chain_name.endswith("(d8:2/h10:2)")
    ions = {f.name: f.mz for f in r.fragments}
    assert ions["Ceramide fragment B"] == pytest.approx(156.1030, abs=0.0001)
    assert ions["[RCOO]-(10:2;O)"] == pytest.approx(183.1027, abs=0.0001)
    assert "M-H-(RCOOH)(10:2;O)" in ions


def test_precursor_specific_products(app):
    pe = record(app, 487.2932, 1178604)
    assert all(
        "Na" not in f.name
        for f in pe.fragments + PositivePECer(8, 2, 14, 2).fragments()
    )
    ahex = record(app, 716.50959, 1391600)
    for peaks in [
        ahex.fragments,
        from_name(ahex.lipid_chain_name).fragments(ahex.adduct),
    ]:
        names = {f.name for f in peaks}
        assert {"M+H-H2O-RCOOH", "M+H-H2O-(RCOOH-H2O)"} <= names
    assert "M+Na-C5H15NO5PNa" in {
        f.name for f in record(app, 493.2437, 1175502).fragments
    }
    assert "M+H-SO3" in {f.name for f in record(app, 458.20544, 1807324).fragments}
    sl = record(app, 404.2476, 367975, "-")
    channels = {f.name: f.mz for f in sl.fragments}
    assert len(channels) == len(sl.fragments) and channels["[HSO3]-"] == 80.9652
    assert {"M-H-ketene", "M-H-ketene-NH3", "M-H-CH4O4S"} <= channels.keys()
    acetate = record(app, 350.23368, 98503, "-")
    assert acetate.precursor_mz == pytest.approx(350.23368209, abs=1e-7)
    assert (
        next(f.mz for f in acetate.fragments if f.name == acetate.adduct)
        == acetate.precursor_mz
    )


@pytest.mark.parametrize(
    "mz,rid,mode",
    [(434.3993, 1071321, "+"), (324.2908, 137899, "-"), (457.2473, 311874, "-")],
)
def test_isobar_keeps_both_assignments(app, mz, rid, mode):
    r = record(app, mz, rid, mode)
    assert len(set(f.mz for f in r.fragments)) == len(r.fragments)
    assert any(" | " in f.name for f in r.fragments)


@pytest.mark.parametrize(
    "mz,rid",
    [
        (1266.659, 1191835),
        (1557.7544, 1193155),
        (577.36385565, 1816793),
        (835.3868, 173717),
        (1181.7517, 1174560),
        (663.8073, 1248200),
    ],
)
def test_display_roundtrip_has_no_scientific_side_effects(app, mz, rid):
    r = record(app, mz, rid)
    before = list(r.fragments)
    display = named_library_record(r)
    assert type(display.fragments) is list
    assert all(not f.name.startswith("Aux ") for f in display.fragments)
    assert indexed_rule_record(replace(display, fragments=list(display.fragments))) == r
    assert r.fragments == before
    search = app._searcher("+")
    peaks = [(f.mz, 100.0) for f in r.fragments]
    peaks.extend((20 + i / 10, 0.2) for i in range(160))
    spectrum = ExperimentalSpectrum(
        "dense", r.precursor_mz, 1.0, "+", normalize_peaks(peaks)
    )
    direct = search._score_sphingo_candidate(spectrum, r)
    restored = search._score_sphingo_candidate(
        spectrum, display, experimental_mz=[p.mz for p in spectrum.peaks]
    )
    assert search._finalize_candidate(spectrum, direct) == search._finalize_candidate(
        spectrum, restored
    )


def test_hexipc_backbone_cutoff(app):
    r = record(app, 858.497449, 185945)
    values = [(f.mz, 100.0) for f in r.fragments if f != BACKBONE_ION]
    subset = [(mz, intensity) for mz, intensity in values if mz != r.precursor_mz]
    scores = []
    for intensity in (0, 0.5, 0.51):
        hit = next(
            row
            for row in app.identify(r.precursor_mz, subset + [(60.04439, intensity)])
            if row["compound_class"] == "Hex-IPC"
        )
        scores.append(hit["total_score"])
    assert scores[0] == scores[1] < scores[2]
    for intensity in (0, 0.5, 0.51):
        rows = app.identify(r.precursor_mz, values + [(60.04439, intensity)])
        item = next(row for row in rows if row["compound_class"] == "Hex-IPC")
        assert item["total_score"] == 100
        assert item["matched_fragment_count"] == len(values) + (intensity > 0.5)
        ions = json.loads(item["ms2_evidence_json"])["fragments"]
        assert any(f["name"] == BACKBONE_ION.name for f in ions) == (intensity > 0.5)


@pytest.mark.parametrize(
    "name,cls",
    [
        ("GD1b(d18:1/16:0)", "GD1b"),
        ("PI-Cer(t18:0/h24:0)", "PI-Cer"),
        ("SL(m10:1/14:1)(OH)", "SL"),
        ("Cer(d18:1/16:0;O2)", "Cer"),
        ("Cer(d18:1/16:0;O3)", "Cer"),
        ("Cer(d18:1/16:0)(dOH)", "Cer"),
        ("Cer(d18:1/16:0)(tOH)", "Cer"),
    ],
)
def test_lcb_order_and_oxygen_suffix(name, cls):
    result = LipidMS2Searcher._canonicalize_chain_name(name, cls)
    assert result == name
    assert report._ecn_coordinates(result)[0] is not None
    if cls == "SL":
        assert report._ecn_coordinates(result) == ("SL(m10:1/x:y)(OH)", 14, 1)
