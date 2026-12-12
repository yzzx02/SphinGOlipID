"""Release regression tests for target lists, acquired peaks and MS2-only runs."""
import gzip
import hashlib
import json
import sqlite3
import subprocess
import tkinter as tk

import pandas as pd
import pytest

from sphingolipid_toolkit import annotation_report, gui, peak_review
from sphingolipid_toolkit.engine import ENGINE_REVISION, config_from_workflow, library_path
from sphingolipid_toolkit.targeted_list import (
    TargetedListConfig, read_target_list, run_targeted_list, target_features,
)
from sphingolipid_toolkit.targeted_mzml_pipeline import TargetedMzMLConfig
from test_reference_engine import write_native_mzml


def test_target_formats_bounds_duplicates_and_collision_energies(tmp_path):
    agilent = tmp_path / "agilent.csv"
    agilent.write_text("TargetedMSMSTable,,,,\nOn,Prec. m/z,Ret. Time (min),Delta Ret. Time (min),Collision Energy\n"
                       "yes,500,2,.4,25\n1,500,2,.4,40\nFALSE,600,2,.4,60", encoding="utf-8-sig")
    engineering = tmp_path / "Targetlist-1.xlsx"
    pd.DataFrame([dict(target=600, 下限=599.9, 上限=600.2, RT=1, Abund=123, Formula="C6H12")]).to_excel(engineering, index=False)
    compound = tmp_path / "mh.csv"
    compound.write_text("#化合物列表\n# Precursor,RT,Start,End,Area,Abund\n700,3,2.8,3.3,150,75", encoding="gb18030")
    config = TargetedListConfig((tmp_path/"a.mzML",), tmp_path/"output.xlsx", (tmp_path,))
    features = target_features(config).set_index("target_mz")
    assert len(features) == 3
    assert features.loc[500, ["rt_min", "rt_max"]].tolist() == pytest.approx([1.8, 2.2])
    assert [r["targetlist_collision_energy"] for r in json.loads(features.loc[500, "targetlist_rows"])] == [25, 40]
    assert features.loc[600, ["mz_min", "mz_max", "rt_min", "rt_max", "target_abund"]].tolist() == [599.9, 600.2, .5, 1.5, 123]
    assert features.loc[700, ["rt_min", "rt_max", "target_area"]].tolist() == [2.8, 3.3, 150]
    separate = TargetedListConfig(config.mzml_files, config.output_file, (agilent, engineering), merge_duplicates=False)
    assert len(target_features(separate)) == 3
    compound.write_bytes("# café\nmz,rt\n500,1".encode("cp1252"))
    assert read_target_list(compound).iloc[0].target_mz == 500


@pytest.mark.parametrize("has_ms1", [False, True])
def test_measurements_audit_review_ecn_and_evidence(tmp_path, monkeypatch, has_ms1):
    path = write_native_mzml(tmp_path / "acquisition.mzML", with_ms1=has_ms1)
    targets = tmp_path / "target.csv"
    targets.write_text("mz,rt,Area,Abund\n538.52,1,,123")
    cfg = TargetedListConfig((path,), tmp_path / "results.xlsx", (targets,), precursor_ppm=25)
    with monkeypatch.context() as guard:
        guard.setattr(subprocess, "Popen", lambda *a, **k: pytest.fail("Unexpected external process"))
        result = run_targeted_list(cfg)
    with pd.ExcelFile(result) as book:
        assert book.sheet_names == ["annotations", "features", "spectrum_matches", "spectrum_audit", "parameters", "input_files"]
        feature = pd.read_excel(book, sheet_name="features").iloc[0]
        row = pd.read_excel(book, sheet_name="annotations").iloc[0]
        audit = pd.read_excel(book, sheet_name="spectrum_audit").iloc[0]
        assert pd.read_excel(book, sheet_name="parameters").set_index("parameter").loc["feature_detection", "value"] == "target_list (no XCMS)"
    assert row.feature_id == row.xcms_peak_id == audit.feature_id == "T000001"
    assert audit.association_status == "linked" and row.native_scan_id == "scan=2"
    assert row.feature_source == "target_list" and peak_review.can_review_peak(row)
    trace, spectrum, rt = peak_review.read_peak_scans(row, path)
    assert spectrum[0][0] == pytest.approx(264.2686)
    external = json.loads(gzip.decompress((tmp_path / row.evidence_file).read_bytes()))
    assert hashlib.sha256(external[row.evidence_sha256].encode()).hexdigest() == row.evidence_sha256
    ions = peak_review._matched_ions(row, tmp_path)
    assert ions and row.matched_fragment_count == len(ions)
    figure = peak_review.peak_figure(row, path, trace, spectrum, rt, matches=ions)
    review = annotation_report.assess_ecn(annotation_report.load_annotation_source(result))
    report = annotation_report.export_annotation_report(review, tmp_path / "report.xlsx")
    exported = pd.read_excel(report, sheet_name="identification_table")
    if has_ms1:
        assert feature.apex_rt_min == pytest.approx(1)
        assert feature.apex_mz == pytest.approx(538.5199 * (1 + 5e-6))
        assert feature.apex_intensity == 10000 and feature.apex_native_scan_id == "scan=1"
        assert feature.peak_area == pytest.approx(19000)
        assert len(trace) == 2 and exported.iloc[0, -1] == pytest.approx(19000)
    else:
        assert audit.ms1_status == "no_ms1_scan_targeted" and trace.shape == (0, 2)
        assert pd.isna(row.apex_rt_min) and pd.isna(row.peak_area) and row.Abund == 123
        assert review.rows.iloc[0].ecn_rt_source == "ms2_acquisition"
        assert review.rows.iloc[0].ecn_rt_min == pytest.approx(61/60)
        assert exported.iloc[:, -1].isna().all()
        assert "No MS1 scans available" in [t.get_text() for t in figure.axes[0].texts]


@pytest.mark.parametrize("mode", ["+", "-"])
def test_polarity_filters_ms1_and_ms2_independently(tmp_path, mode):
    path = write_native_mzml(tmp_path / "mixed.mzML")
    text = path.read_text()
    # Keep a positive parent, mark the sole MS2 and the second survey negative.
    start = text.index('id="scan=2"')
    path.write_text(text[:start] + text[start:].replace('MS:1000130" name="positive scan', 'MS:1000129" name="negative scan'))
    targets = tmp_path / "mh.csv"
    targets.write_text("Precursor,RT,Area\n538.52,1,900")
    cfg = TargetedListConfig((path,), tmp_path/"results.xlsx", (targets,), polarity=mode, precursor_ppm=25)
    result = run_targeted_list(cfg)
    audit = pd.read_excel(result, sheet_name="spectrum_audit")
    feature = pd.read_excel(result, sheet_name="features").iloc[0]
    assert feature.apex_native_scan_id == ("scan=1" if mode == "+" else "scan=3")
    assert audit.native_scan_id.tolist() == ([] if mode == "+" else ["scan=2"])
    assert pd.isna(feature.peak_area)  # One same-polarity time point cannot define an integral.


def test_weight_forwarding_and_release_lock(tmp_path):
    config = TargetedMzMLConfig(tmp_path, None, tmp_path, polarity="-", min_relative_intensity=.01,
                                acidic_weights={"GM3": (50, 25, 25)})
    identification = config_from_workflow(config)
    assert identification.acidic_weights["GM3"] == (50, 25, 25) and identification.min_relative_intensity == .01
    assert ENGINE_REVISION == "sphingolipid-integrity-20261212"
    for mode, count, sha in (
        ("+", 753576, "58e90463e686a759e24281f744e6b4ed8930d2184e61c3fbcb915e77ab2f6597"),
        ("-", 348895, "253d2739ae447a7d927800d31d50defd8f844acb7c805c2cf784758d5798ca4a"),
    ):
        path = library_path(mode)
        with sqlite3.connect(path.as_uri()+"?mode=ro", uri=True) as con:
            assert con.execute("SELECT COUNT(*) FROM entries").fetchone()[0] == count
        assert hashlib.sha256(path.read_bytes()).hexdigest() == sha


def test_gui_mode_switch_at_minimum_window(tmp_path):
    root = tk.Tk()
    app = gui.SphinGOlipIDApp(root)
    try:
        root.geometry("1000x640")
        app.selection.mzml_files = (write_native_mzml(tmp_path/"a.mzML"),)
        app.selection.output_file = tmp_path/"out.xlsx"
        target = tmp_path/"t.csv"
        target.write_text("mz,rt\n500,1")
        assert app.acidic_weights == {}
        for mode in [gui.TARGETED_MODE, gui.UNTARGETED_MODE]:
            app.workflow_mode.set(mode)
            root.update()
            targeted = mode == gui.TARGETED_MODE
            assert bool(app.target_picker.winfo_ismapped()) == targeted
            assert all(bool(w.winfo_ismapped()) != targeted for w in app.xcms_controls)
            if targeted:
                assert app.run_button.instate(["disabled"])
                app.selection.target_lists = (target,)
                app.parameter_vars["noise"].set("invalid")
                app._refresh_selection_labels()
                assert isinstance(app._build_config(), TargetedListConfig)
                app.parameter_vars["noise"].set("1000")
            else:
                assert isinstance(app._build_config(), gui.UntargetedConfig)
            stack = [app.setup_page]
            while stack:
                parent = stack.pop()
                for w in parent.winfo_children():
                    if w.winfo_ismapped():
                        assert w.winfo_x() >= 0 and w.winfo_y() >= 0
                        assert w.winfo_x() + w.winfo_width() <= parent.winfo_width()
                        assert w.winfo_y() + w.winfo_height() <= parent.winfo_height()
                        stack.append(w)
    finally:
        app._on_close()


def test_ecn_models_acquired_rt_without_area_column(tmp_path):
    from sphingolipid_toolkit.result_writer import write_identification_workbook
    rows = [dict(source_path="sample.mzML", polarity="+", xcms_peak_id=f"T{i:06d}",
                 feature_source="target_list", lipid_name=f"Cer(d18:1/{carbon}:0)", adduct="[M+H]+",
                 observed_mz=538 + i*28, apex_rt_min=None, observed_rt=2+i, rank=1, total_score=80)
            for i, carbon in enumerate((16, 18, 20))]
    path = write_identification_workbook({
        "annotations": pd.DataFrame(rows), "input_files": pd.DataFrame([dict(source_path="sample.mzML",source_file="sample.mzML")]),
        "parameters": pd.DataFrame([("feature_detection", "target_list (no XCMS)")], columns=["parameter","value"])
    }, tmp_path/"targeted.xlsx")
    review = annotation_report.assess_ecn(annotation_report.load_annotation_source(path))
    assert len(review.models) == 1
    assert review.rows.ecn_status.eq("within_window").all()
    assert review.rows.apex_rt_min.isna().all()
    output = annotation_report.export_annotation_report(review, tmp_path/"report.xlsx")
    assert pd.read_excel(output, sheet_name="identification_table").iloc[:, -1].isna().all()
