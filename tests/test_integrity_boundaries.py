"""Boundary cases shared by spectrum search, RT review and result export."""

from dataclasses import replace
import gzip
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
from openpyxl import load_workbook

from sphingolipid_toolkit import (
    annotation_report as ar,
    library_catalog,
    peak_review,
    result_writer as rw,
)
from sphingolipid_toolkit.engine import SphingolipidIdentifier
from sphingolipid_toolkit.targeted_list import TargetedListConfig, target_features
from sphingolipid_toolkit._vendor.lipidgate.ms2.matching import (
    match_fragments,
    within_precursor_window,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.models import (
    CandidateScore,
    ExperimentalPeak,
    ExperimentalSpectrum,
    FragmentRecord,
    LibraryRecord,
    normalize_peaks,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.precursor_refinement import (
    MS1PrecursorRefiner,
    MS1Survey,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.search import LipidMS2Searcher as Search
from sphingolipid_toolkit._vendor.lipidgate.ms2.spectrum_preparation import (
    prepare_spectrum,
)


@pytest.mark.parametrize("polarity,opposite", [("+", "-"), ("-", "+")])
def test_refine_ignores_wrong_polarity_in_both_directions(polarity, opposite):
    parent = MS1Survey("same", "1", 59, [500.0001], [10], polarity=polarity)
    foreign = MS1Survey("other", "2", 60, [500.0002], [10], polarity=opposite)
    refiner = MS1PrecursorRefiner([parent, foreign])
    assert refiner.refine(500, 61, polarity=polarity).status == "ms1_peak_not_confirmed"
    assert (
        refiner.refine(500, 61, "other", polarity=polarity).status
        == "referenced_ms1_missing"
    )
    confirmed = MS1PrecursorRefiner(
        [parent, foreign, replace(parent, rt_seconds=62, native_id="next")]
    )
    assert confirmed.refine(500, 61, polarity=polarity).ms1_native_id == "same"


@pytest.mark.parametrize(
    "charge,valid",
    [
        (1, False),
        (2, True),
        (None, True),
        (-2, False),
        (2.9, False),
        (0, False),
        (np.inf, False),
        (True, False),
    ],
)
def test_signed_integral_charge(charge, valid):
    spectrum = ExperimentalSpectrum("1", 500, 1, "+", [], precursor_charge=charge)
    r = LibraryRecord(1, "GM3", "GM3", "GM3", 500, "[M+2H]2+")
    assert Search._candidate_charge_is_compatible(spectrum, r) == valid
    assert Search._candidate_charge_is_compatible(
        replace(spectrum, polarity="-", precursor_charge=-3),
        replace(r, adduct="[M-3H]3-"),
    )


def test_keto_and_search_share_symmetric_window():
    theoretical = 300.2897059
    with SphingolipidIdentifier() as app:
        for sign in (1, -1):
            for offset in (9.99995, 10, 10.00005):
                mz = theoretical * (1 + sign * offset * 1e-6)
                in_range = offset <= 10
                assert within_precursor_window(mz, theoretical, 10) == in_range
                assert (
                    any(r.compound_class == "KetoSPB" for r in app.find_candidates(mz))
                    == in_range
                )
                rows = app.identify(mz, [(270.2791, 100)])
                assert any(r["compound_class"] == "KetoSPB" for r in rows) == in_range


def test_overlap_uses_both_peaks_and_duplicates_do_not_count_twice():
    ions = [FragmentRecord(m, str(m), "Common") for m in [500.0, 500.015]]
    peaks = normalize_peaks([(499.993, 30), (500.007, 100)])
    for ordered in (ions, ions[::-1]):
        matches = match_fragments(peaks, ordered, lambda mz: mz * 20e-6)
        assert {(m.fragment.mz, m.experimental_peak.mz) for m in matches} == {
            (500, 499.993),
            (500.015, 500.007),
        }
    same = [ExperimentalPeak(500.007, i, i / 100) for i in (20, 100)]
    (only,) = match_fragments(same, ions, lambda mz: 0.01)
    assert only.experimental_peak.intensity == 100


def test_skipped_candidate_cannot_establish_secondary_tie():
    s = object.__new__(Search)
    r = LibraryRecord(
        1, "SPB", "SPB(d18:1)", "SPB(d18:1)", 300.29, "[M+H]+", polarity="+"
    )
    candidates = [
        CandidateScore(replace(r, record_id=i), score, True, [], 0.0, "chain_level")
        for i, score in enumerate([90.0, 80.0, 80.0])
    ]
    assert s._select_results_for_output(candidates, 3) == candidates[:1]
    tied = [replace(c, total_score=90.0) for c in candidates]
    assert s._select_results_for_output(tied, 1) == tied


def test_preparation_removes_nonfinite_peaks_before_normalizing():
    values = [
        (np.nan, 100.0),
        (110.0, np.inf),
        (120.0, np.nan),
        (90.0, 0.0),
        (130.0, 50.0),
        (130.0, 5.0),
    ]
    spec = prepare_spectrum(
        scan_id="1",
        raw_mz=500,
        rt_seconds=60,
        raw_peaks=values,
        polarity="+",
        charge=1,
        parent_native="",
        refiner=MS1PrecursorRefiner([]),
        source="test",
        min_relative_intensity=0.002,
    )
    assert spec.peaks == [ExperimentalPeak(130.0, 50.0, 1.0)]


@pytest.mark.parametrize("signal", [[], [0.0]])
def test_empty_tandem_plot(signal):
    row = pd.Series(
        dict(
            lipid_name="GM3(d18:1/16:0)",
            polarity="+",
            adduct="[M+H]+",
            observed_mz=1153.0,
            matched_fragment_count=0,
            total_score=0.0,
            mz_min=1152.0,
            mz_max=1154.0,
            rt_min=1.0,
            rt_max=2.0,
        )
    )
    chart = peak_review.peak_figure(
        row,
        "test.mzML",
        np.empty((0, 2)),
        (np.arange(len(signal)) + 200, np.array(signal)),
        1.5,
        matches=[],
    )
    assert len(chart.axes) == 2


@pytest.mark.parametrize("label", ["Y1", "Aux Y1"])
def test_copy_checks_hash_even_if_no_relabeling(tmp_path, label):
    key = "a" * 64
    payload = json.dumps({"fragments": [{"name": label}]})
    (tmp_path / "ions.json.gz").write_bytes(
        gzip.compress(json.dumps({key: payload}).encode())
    )
    row = dict(
        ms2_evidence_json=json.dumps({"external_evidence_sha256": key}),
        evidence_file="ions.json.gz",
        evidence_sha256=key,
    )
    source = tmp_path / "source.xlsx"
    pd.DataFrame([row]).to_excel(source, index=False)
    with pytest.raises(ValueError, match="checksum"):
        rw.copy_identification_bundle(source, tmp_path / "copy.xlsx")
    assert not (tmp_path / "copy.xlsx").exists()


@pytest.mark.parametrize("multi", [True, False])
def test_non_evidence_text_is_lossless_after_excel_save_as(tmp_path, multi):
    raw = json.dumps([{"source": "文" * 36000}], ensure_ascii=False)
    df = pd.DataFrame([dict(targetlist_rows=raw, xcms_peak_id="001")])
    path = tmp_path / "original.xlsx"
    if multi:
        rw.write_identification_workbook({"annotations": df}, path)
    else:
        rw.write_identifications(df, path)
    copy = rw.copy_identification_bundle(path, tmp_path / "copy.xlsx")
    book = load_workbook(copy, read_only=True)
    try:
        key = json.loads(book.worksheets[0]["A2"].value)["long_text_sha256"]
        chunks = list(book["long_text"].values)[1:]
        assert all(k == key for k, part, text in chunks)
        assert "".join(t for _, _, t in sorted(chunks)) == raw
        assert key == hashlib.sha256(raw.encode()).hexdigest()
    finally:
        book.close()
    assert pd.read_excel(copy, dtype=rw.SCAN_ID_DTYPES).xcms_peak_id.iloc[0] == "001"


@pytest.mark.parametrize("checksum", ["invalid", "f" * 64])
def test_invalid_whole_file_digest_is_rejected(tmp_path, checksum):
    source = tmp_path / "source.xlsx"
    sidecar = tmp_path / "evidence.json.gz"
    sidecar.write_bytes(gzip.compress(b"{}"))
    pd.DataFrame([dict(evidence_file=sidecar.name, evidence_sha256=checksum)]).to_excel(
        source, index=False
    )
    with pytest.raises(ValueError, match="checksum"):
        rw.copy_identification_bundle(source, tmp_path / "dest" / "copy.xlsx")


def test_report_preserves_old_and_new_long_text(tmp_path):
    a, b = "A" * 40000, "=B" * 20000
    source = rw.write_identifications(
        pd.DataFrame({"targetlist_rows": [a]}), tmp_path / "source.xlsx"
    )
    path = rw.copy_identification_bundle(
        source,
        tmp_path / "copy.xlsx",
        report_tables={"review": pd.DataFrame({"details": [a, b]})},
    )
    book = load_workbook(path, read_only=True)
    try:
        parts = list(book["long_text"].values)[1:]
        for value in (a, b):
            key = hashlib.sha256(value.encode()).hexdigest()
            assert "".join(t for k, _, t in sorted(parts) if k == key) == value
    finally:
        book.close()


def test_area_validation_and_identifier_text(tmp_path):
    path = tmp_path / "bad.xlsx"
    for value in ["bad", 0]:
        row = dict(
            source_path="a",
            polarity="+",
            xcms_peak_id="001",
            lipid_name="Cer(d18:1/16:0)",
            adduct="[M+H]+",
            observed_mz=538.5,
            apex_rt_min=2.0,
            peak_area=value,
        )
        rw.write_identification_workbook(
            {
                "annotations": pd.DataFrame([row]),
                "input_files": pd.DataFrame([dict(source_path="a", source_file="a")]),
            },
            path,
        )
        if value == "bad":
            with pytest.raises(ValueError, match="areas"):
                ar.load_annotation_source(path)
        else:
            assert (
                ar.load_annotation_source(path).annotations.xcms_peak_id.iloc[0]
                == "001"
            )


def test_lower_rank_points_do_not_change_iup_inversion():
    group = pd.DataFrame(
        dict(
            ecn_family=["x"] * 4,
            acyl_double_bonds=[1] * 4,
            acyl_carbon=[16, 18, 16, 16],
            ecn_rt_min=[5, 5.3, 8, 9],
            rank=[1, 1, 2, 2],
        )
    )
    curve = {
        "细类": "x",
        "不饱和度": 0,
        "x最小": 14,
        "x最大": 20,
        "拟合类型": "Linear",
        "参数": [0.1, 5.0],
    }
    output = group.copy()
    ar._review_short_series(output, group, [curve], 0.10)
    assert output.ecn_status.tolist()[:2] == ["iup_verified", "iup_verified"]


def test_bad_oxygen_empty_name_column_and_overflow(tmp_path):
    for bad in [";O0", ";O99"]:
        assert ar._ecn_coordinates(f"Cer(d18:1/16:0{bad})") == (None, None, None)
    result = library_catalog.normalize_result_names(
        pd.DataFrame({"lipid_name": [np.nan], "matched_fragments": ["Aux Y1"]})
    )
    assert result.at[0, "matched_fragments"] == "Y1"
    path = tmp_path / "target.csv"
    path.write_text("mz,rt\n1e308,1\n")
    cfg = TargetedListConfig((tmp_path / "mz.mzML",), tmp_path / "out.xlsx", (path,))
    with pytest.raises(ValueError, match="finite"):
        target_features(cfg)
