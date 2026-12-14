"""Target-list feature detection and identification in centroided mzML."""
from __future__ import annotations

import argparse
import csv
import io
import json
import logging
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from pyteomics import mzml

from .engine import ENGINE_REVISION, SphingolipidIdentifier, compatible_frame, config_from_workflow
from .io_utils import InputValidationError
from .reference_pipeline import iter_prepared_mzml
from .source_fragments import annotate_ms1
from .result_writer import write_identification_workbook
from .targeted_mzml_pipeline import _extract_scan_rt
from .untargeted import select_feature_annotations


ALIASES = {
    "target_mz": ("prec. m/z", "target", "precursor", "mz", "m/z", "precursor_mz"),
    "ms1_rt": ("ret. time (min)", "rt", "rt_min", "rt (min)"),
    "mz_min": ("下限", "mz_min"), "mz_max": ("上限", "mz_max"),
    "rt_start": ("start", "rt_start"), "rt_end": ("end", "rt_end"),
    "delta_rt": ("delta ret. time (min)",),
    "targetlist_collision_energy": ("collision energy",),
    "target_area": ("area",), "target_abund": ("abund",),
    "formula": ("formula",), "enabled": ("on",),
}


def target_files(paths):
    if isinstance(paths, (str, Path)):
        paths = [paths]
    result = {}
    for item in paths:
        path = Path(item).resolve()
        files = sorted(path.rglob("*")) if path.is_dir() else [path]
        for candidate in files:
            if candidate.suffix.lower() in (".csv", ".xlsx") and not candidate.name.startswith("~$"):
                if not candidate.is_file():
                    raise FileNotFoundError(candidate)
                result[candidate] = None
    if not result:
        raise InputValidationError("Select a CSV file, XLSX workbook or folder containing target lists.")
    return tuple(result)


def _records(rows, path, sheet):
    columns = {}
    found = False
    numeric_keys = [key for key in ALIASES if key not in ("formula", "enabled")]
    for number, cells in enumerate(rows, 1):
        if not cells or not any(v is not None and str(v).strip() for v in cells):
            continue
        first = str(cells[0] or "").strip()
        if not found:
            names = [str(v or "").strip().lstrip("# ").casefold() for v in cells]
            columns = {key: names.index(alias) for key, aliases in ALIASES.items()
                       for alias in aliases if alias in names}
            found = {"target_mz", "ms1_rt"} <= columns.keys()
            continue
        if first.startswith("#"):
            continue
        values = {key: cells[i] if i < len(cells) else None for key, i in columns.items()}
        if "enabled" in values and str(values.pop("enabled")).strip().lower() not in ("true", "1", "1.0", "yes"):
            continue
        record = {}
        for key in numeric_keys:
            value = values.get(key)
            if value is None or not str(value).strip():
                record[key] = np.nan
                continue
            try:
                value = float(value)
            except (TypeError, ValueError) as exc:
                raise InputValidationError(f"{path} {sheet} row {number}: invalid {key}") from exc
            if not math.isfinite(value) or value < 0:
                raise InputValidationError(f"{path} {sheet} row {number}: invalid {key}")
            record[key] = value
        if not (record["target_mz"] > 0 and pd.notna(record["ms1_rt"])):
            continue
        yield dict(record, formula=values.get("formula"), source_targetlist_file=str(path),
                   targetlist_sheet=sheet, targetlist_row=number, targetlist_group=path.parent.name,
                   targetlist_name=path.stem)
    if not found:
        raise InputValidationError(f"Empty targetlist or missing precursor and RT columns: {path} {sheet}")


def read_target_list(path):
    path = Path(path)
    if path.suffix.lower() == ".xlsx":
        book = load_workbook(path, read_only=True, data_only=True)
        try:
            records = list(_records(book.active.values, path, book.active.title))
        finally:
            book.close()
    else:
        raw = path.read_bytes()
        for encoding in ("utf-8-sig", "gb18030", "cp1252"):
            try:
                content = raw.decode(encoding)
                break
            except UnicodeDecodeError:
                continue
        else:
            raise InputValidationError(f"Cannot decode target list: {path}")
        records = list(_records(csv.reader(io.StringIO(content)), path, ""))
    columns = [k for k in ALIASES if k != "enabled"] + [
        "source_targetlist_file", "targetlist_sheet", "targetlist_row", "targetlist_group", "targetlist_name"]
    return pd.DataFrame(records, columns=columns)


@dataclass(frozen=True)
class TargetedListConfig:
    mzml_files: tuple[Path, ...]
    output_file: Path
    target_lists: tuple[Path, ...]
    polarity: str = "+"
    precursor_ppm: float | None = 10.
    fragment_ppm: float | None = 20.
    fragment_da: float | None = None
    min_total_score: float = 50.
    min_relative_intensity: float = .002
    top_n: int = 1
    rt_tolerance_min: float = .50
    merge_duplicates: bool = True
    acidic_weights: dict = field(default_factory=dict)
    precursor_da: float | None = None

    def __post_init__(self):
        inputs = tuple(Path(p).resolve() for p in self.mzml_files)
        if not inputs or len(set(inputs)) != len(inputs) or any(p.suffix.lower() != ".mzml" for p in inputs):
            raise ValueError("Select distinct mzML files.")
        targets = target_files(self.target_lists)
        output = Path(self.output_file).resolve()
        if output.suffix.lower() != ".xlsx" or output in targets:
            raise ValueError("Choose an .xlsx output file separate from the target lists.")
        if self.polarity not in ("+", "-") or not math.isfinite(self.rt_tolerance_min) or self.rt_tolerance_min <= 0:
            raise ValueError("Choose a valid polarity and a finite, positive RT tolerance.")
        object.__setattr__(self, "mzml_files", inputs)
        object.__setattr__(self, "target_lists", targets)
        object.__setattr__(self, "output_file", output)
        config_from_workflow(self)


def target_features(config):
    raw = pd.concat([read_target_list(p) for p in config.target_lists], ignore_index=True)
    if raw.empty:
        raise InputValidationError("The target lists contain no enabled targets.")
    with np.errstate(over="ignore", invalid="ignore"):
        delta = config.precursor_da if config.precursor_da is not None else raw.target_mz * config.precursor_ppm * 1e-6
    if not np.isfinite(delta).all():
        raise InputValidationError("Target m/z exceeds the finite ppm window range.")
    half = raw.delta_rt.div(2).where(raw.delta_rt.gt(0), config.rt_tolerance_min)
    raw["mz_min"] = raw.mz_min.fillna(raw.target_mz - delta)
    raw["mz_max"] = raw.mz_max.fillna(raw.target_mz + delta)
    raw["rt_min"] = raw.rt_start.fillna((raw.ms1_rt - half).clip(lower=0))
    raw["rt_max"] = raw.rt_end.fillna(raw.ms1_rt + half)
    bounds = raw[["mz_min", "mz_max", "rt_min", "rt_max"]]
    if not np.isfinite(bounds.to_numpy()).all() or raw.mz_min.le(0).any():
        raise InputValidationError("Target bounds must be finite and mass bounds positive.")
    if not (raw.target_mz.between(raw.mz_min, raw.mz_max) & raw.ms1_rt.between(raw.rt_min, raw.rt_max)).all():
        raise InputValidationError("Target m/z or RT lies outside the specified bounds.")
    # Preserve incompatible quantitative measurements as independent targets.
    keys = ["target_mz", "ms1_rt", "mz_min", "mz_max", "rt_min", "rt_max", "target_area", "target_abund", "formula"]
    raw["group"] = raw.groupby(keys, sort=False, dropna=False).ngroup() if config.merge_duplicates else raw.index
    records = []
    for number, (_, group) in enumerate(raw.groupby("group", sort=False), 1):
        item = group.iloc[0][keys].to_dict()
        refs = group[["source_targetlist_file", "targetlist_sheet", "targetlist_row", "targetlist_collision_energy"]]
        feature_id = f"T{number:06d}"
        records.append(dict(item, feature_mz=item["target_mz"], feature_id=feature_id,
                            xcms_peak_id=feature_id, feature_source="target_list",
                            targetlist_row_count=len(group), targetlist_rows=refs.to_json(orient="records", force_ascii=False)))
    return pd.DataFrame(records)


def measure_target_features(template, path, polarity):
    """Integrate summed centroid intensities in seconds, including zero-signal scans."""
    features = template.copy()
    features["source_path"], features["source_file"], features["polarity"] = str(path), path.name, polarity
    starts, ends, lows, highs = (features[c].to_numpy() for c in ("rt_min", "rt_max", "mz_min", "mz_max"))
    count = len(features)
    integrated = np.zeros(count, dtype=bool)
    last_rt, last_y, area = np.full(count, np.nan), np.zeros(count), np.zeros(count)
    apex_y, apex_rt, apex_mz = np.full(count, np.nan), np.full(count, np.nan), np.full(count, np.nan)
    apex_id = np.full(count, "", dtype=object)
    ms1_scans = 0
    mode = "positive scan" if polarity == "+" else "negative scan"
    with mzml.MzML(str(path), use_index=False) as reader:
        for raw in reader:
            if raw.get("ms level") != 1 or mode not in raw:
                continue
            ms1_scans += 1
            rt = _extract_scan_rt(raw)
            if rt is None:
                continue
            active = np.flatnonzero((starts <= rt) & (rt <= ends))
            if not len(active):
                continue
            mass = np.asarray(raw.get("m/z array", []))
            signal = np.asarray(raw.get("intensity array", []))
            valid = np.isfinite(mass) & np.isfinite(signal) & (signal > 0)
            mass, signal = mass[valid], signal[valid]
            order = np.argsort(mass, kind="stable")
            mass, signal = mass[order], signal[order]
            for i, left, right in zip(active, np.searchsorted(mass, lows[active]),
                                      np.searchsorted(mass, highs[active], side="right")):
                y = float(signal[left:right].sum())
                if np.isfinite(last_rt[i]):
                    if rt < last_rt[i]:
                        raise ValueError(f"MS1 retention times out of acquisition order: {path}")
                    integrated[i] |= rt > last_rt[i]
                    area[i] += (rt - last_rt[i]) * 30 * (last_y[i] + y)
                last_rt[i], last_y[i] = rt, y
                if y > 0 and (np.isnan(apex_y[i]) or y > apex_y[i]):
                    apex_y[i], apex_rt[i], apex_id[i] = y, rt, str(raw["id"])
                    apex_mz[i] = float(np.dot(mass[left:right], signal[left:right]) / y)
    features["apex_intensity"], features["apex_rt_min"] = apex_y, apex_rt
    features["apex_mz"], features["apex_native_scan_id"] = apex_mz, apex_id
    features["peak_area"] = np.where(integrated, area, np.nan) if ms1_scans else features.target_area
    features["signal_intensity"] = apex_y if ms1_scans else features.target_abund
    features["quantitation_source"] = "ms1_eic" if ms1_scans else "target_list"
    return features, ms1_scans


def _nearest_feature(features, mass, rt):
    eligible = features.loc[(features.mz_min <= mass) & (mass <= features.mz_max) &
                            (features.rt_min <= rt) & (rt <= features.rt_max)]
    if eligible.empty:
        return None
    # Each coordinate is scaled by the applicable side of its own window.
    mw = np.where(mass < eligible.feature_mz, eligible.feature_mz - eligible.mz_min, eligible.mz_max - eligible.feature_mz)
    tw = np.where(rt < eligible.ms1_rt, eligible.ms1_rt - eligible.rt_min, eligible.rt_max - eligible.ms1_rt)
    distance = (eligible.feature_mz - mass).abs() / np.maximum(mw, 1e-12) + (eligible.ms1_rt - rt).abs() / np.maximum(tw, 1e-12)
    return distance.idxmin()


AUDIT_COLUMNS = ["source_file", "source_path", "polarity", "native_scan_id", "ms2_rt_min", "precursor_mz",
                 "precursor_mz_raw", "preceding_ms1_native_id", "ms1_status", "feature_id", "xcms_peak_id",
                 "association_status", "passing_candidate_count"]


def run_targeted_list(config: TargetedListConfig, logger=None):
    logger = logger or logging.getLogger(__name__)
    for path in config.mzml_files:
        if not path.is_file():
            raise FileNotFoundError(path)
    template = target_features(config)
    tables, inputs, rows, audits = [], [], [], []
    identification = config_from_workflow(config)
    with SphingolipidIdentifier(identification) as identifier:
        for path in config.mzml_files:
            logger.info("Measuring MS1 peak apices: %s", path.name)
            features, count = measure_target_features(template, path, config.polarity)
            qualified = np.zeros(len(features), dtype=int)
            identified = qualified.copy()
            logger.info("Matching acquired MS2: %s", path.name)
            for spectrum in iter_prepared_mzml(path, identification.min_relative_intensity, polarity=config.polarity):
                refinement = spectrum.metadata["precursor_refinement"]
                native = spectrum.metadata["native_scan_id"]
                status = refinement["status"] if count else "no_ms1_scan_targeted"
                audit = dict(source_file=path.name, source_path=str(path), polarity=config.polarity,
                             native_scan_id=native, ms2_rt_min=spectrum.rt_minutes, precursor_mz=spectrum.precursor_mz,
                             precursor_mz_raw=refinement["raw_mz"], preceding_ms1_native_id=refinement["ms1_native_id"],
                             ms1_status=status, association_status="outside_target_windows", passing_candidate_count=0)
                audits.append(audit)
                index = _nearest_feature(features, spectrum.precursor_mz, spectrum.rt_minutes)
                if index is None:
                    continue
                feature = features.loc[index].to_dict()
                candidates = identifier.score_spectrum(spectrum)
                qualified[index] += 1
                identified[index] += bool(candidates)
                audit.update(feature_id=feature["feature_id"], xcms_peak_id=feature["feature_id"],
                             association_status="linked", passing_candidate_count=len(candidates))
                for candidate in candidates:
                    candidate.update(feature, native_scan_id=native, ms1_status=status,
                                     collision_energy=spectrum.metadata["collision_energy"])
                rows.extend(candidates)
            features["qualified_ms2_count"], features["identified_ms2_count"] = qualified, identified
            features["annotation_status"] = np.select([identified > 0, qualified > 0],
                ["identified", "no_passing_ms2_candidate"], default="no_qualified_local_ms2")
            tables.append(features)
            inputs.append(dict(source_path=str(path), source_file=path.name, size_bytes=path.stat().st_size,
                               same_polarity_ms1_scans=count))
    matches = compatible_frame(rows)
    isotope_status = "No eligible MS1 groups"
    if rows:
        matches["Abund"] = matches["signal_intensity"] = [row["signal_intensity"] for row in rows]
        if matches["apex_rt_min"].notna().any():
            logger.info("Checking coeluting MS1 isotopes")
            isotope_status = annotate_ms1(matches, config, logger, isf=False)
    from . import __version__
    settings = {k: json.dumps(v, default=str, ensure_ascii=False) if isinstance(v, (tuple, dict)) else str(v)
                if isinstance(v, Path) else v for k, v in asdict(config).items()}
    settings.update(application="SphinGOlipID", version=__version__, engine_revision=ENGINE_REVISION,
                    feature_detection="target_list (no XCMS)", isotope_screen=isotope_status,
                    eic_area_units="intensity * seconds",
                    library_revision_json=(Path(__file__).parent / "data/library_revision.json").read_text(encoding="utf-8"))
    write_identification_workbook({"annotations": select_feature_annotations(matches),
        "features": pd.concat(tables, ignore_index=True), "spectrum_matches": matches,
        "spectrum_audit": pd.DataFrame(audits, columns=AUDIT_COLUMNS),
        "parameters": pd.DataFrame(settings.items(), columns=["parameter", "value"]),
        "input_files": pd.DataFrame(inputs)}, config.output_file, external_evidence=True)
    return config.output_file


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mzml_files", nargs="+", type=Path)
    parser.add_argument("--target-list", dest="target_lists", nargs="+", action="extend", required=True, type=Path)
    parser.add_argument("--output", dest="output_file", required=True, type=Path)
    parser.add_argument("--polarity", choices=("+", "-"), default="+")
    precursor = parser.add_mutually_exclusive_group()
    precursor.add_argument("--precursor-ppm", type=float)
    precursor.add_argument("--precursor-da", type=float)
    tolerance = parser.add_mutually_exclusive_group()
    tolerance.add_argument("--fragment-ppm", type=float)
    tolerance.add_argument("--fragment-da", type=float)
    parser.add_argument("--rt-tolerance-min", type=float, default=.50)
    parser.add_argument("--merge-duplicates", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-relative-intensity", type=float, default=.002)
    parser.add_argument("--min-total-score", type=float, default=50.)
    parser.add_argument("--top-n", type=int, default=1)
    parser.add_argument("--acidic-weights", type=json.loads, default={}, metavar="JSON")
    args = parser.parse_args(argv)
    if args.precursor_ppm is None and args.precursor_da is None:
        args.precursor_ppm = 10.
    if args.fragment_ppm is None and args.fragment_da is None:
        args.fragment_ppm = 20.
    try:
        run_targeted_list(TargetedListConfig(**vars(args)))
    except (OSError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
