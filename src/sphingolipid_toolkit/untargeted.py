"""XCMS local MS1 features linked to the unchanged current MS2 identifier."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from importlib.resources import files
import json
import logging
import math
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .engine import ENGINE_REVISION, IdentificationConfig, SphingolipidIdentifier, compatible_frame, library_path
from .io_utils import protected_library_paths
from .peak_overlap import OverlapReview
from .reference_pipeline import iter_prepared_mzml
from .result_writer import write_identification_workbook
from .source_fragments import SCREEN_VERSION, annotate_ms1


XCMS_CENTERS = ("wMean", "mean", "apex", "wMeanApex3", "meanApex3")


def automatic_xcms_values(precursor_ppm, noise):
    """Effective centWave values for fields that follow the main settings."""
    return {
        "xcms_roi_ppm": precursor_ppm if precursor_ppm is not None else 10.,
        "xcms_prefilter_intensity": noise,
    }


def validate_xcms_options(options):
    ppm = options["xcms_roi_ppm"]
    intensity = options["xcms_prefilter_intensity"]
    scans = options["xcms_prefilter_scans"]
    integrate = options["xcms_integrate"]
    if ppm is not None and (not math.isfinite(ppm) or ppm <= 0):
        raise ValueError("XCMS ROI tolerance must be finite and positive (ppm).")
    if type(scans) is not int or not 1 <= scans <= 2147483647:
        raise ValueError("XCMS prefilter scans must be a positive integer.")
    if intensity is not None and (not math.isfinite(intensity) or intensity < 0):
        raise ValueError("XCMS prefilter intensity must be finite and nonnegative.")
    if not math.isfinite(options["xcms_mzdiff"]):
        raise ValueError("XCMS mzdiff must be finite.")
    if options["xcms_mz_center_fun"] not in XCMS_CENTERS:
        raise ValueError("Unknown XCMS m/z center function.")
    if type(integrate) is not int or integrate not in (1, 2):
        raise ValueError("XCMS integration method must be 1 or 2.")
    if not isinstance(options["xcms_fitgauss"], bool):
        raise ValueError("XCMS Gaussian fitting must be enabled or disabled.")


@dataclass(frozen=True)
class UntargetedConfig:
    mzml_files: tuple[Path, ...]
    output_file: Path
    polarity: str = "+"
    precursor_ppm: float | None = 10.0
    fragment_ppm: float | None = 20.0
    fragment_da: float | None = None
    min_total_score: float = 50.0
    top_n: int = 1
    peakwidth_min: float = 5.0
    peakwidth_max: float = 60.0
    noise: float = 1000.0
    snthresh: float = 3.0
    save_intermediate: bool = False
    rscript_path: Path | None = None
    acidic_weights: dict[str, tuple[float, ...]] = field(default_factory=dict)
    precursor_da: float | None = None
    xcms_roi_ppm: float | None = None
    xcms_prefilter_scans: int = 3
    xcms_prefilter_intensity: float | None = None
    xcms_mzdiff: float = -0.001
    xcms_mz_center_fun: str = "wMean"
    xcms_integrate: int = 1
    xcms_fitgauss: bool = False

    def centwave_settings(self):
        """Resolve defaults only for execution, so changed MS1 or noise values propagate."""
        settings = {key: value for key, value in vars(self).items() if key.startswith("xcms_")}
        for key, value in automatic_xcms_values(self.precursor_ppm, self.noise).items():
            if settings[key] is None:
                settings[key] = value
        return settings

    def __post_init__(self):
        object.__setattr__(self, "mzml_files", tuple(Path(p).resolve() for p in self.mzml_files))
        object.__setattr__(self, "output_file", Path(self.output_file).resolve())
        if self.rscript_path is not None:
            object.__setattr__(self, "rscript_path", Path(self.rscript_path))
        if not self.mzml_files or len(set(self.mzml_files)) != len(self.mzml_files):
            raise ValueError("Select one or more distinct mzML files.")
        if any(p.suffix.lower() != ".mzml" for p in self.mzml_files):
            raise ValueError("Input files must be mzML.")
        if self.output_file.suffix.lower() != ".xlsx":
            raise ValueError("Choose an .xlsx output workbook.")
        if self.output_file in self.mzml_files:
            raise ValueError("Choose an output file separate from the source data.")
        if self.polarity not in ("+", "-"):
            raise ValueError("Select positive or negative polarity.")
        for key in ("peakwidth_min", "peakwidth_max", "snthresh"):
            value = getattr(self, key)
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"{key} must be finite and positive.")
        if self.peakwidth_min >= self.peakwidth_max:
            raise ValueError("Minimum peak width must be less than maximum peak width (seconds).")
        if not math.isfinite(self.noise) or self.noise < 0:
            raise ValueError("The noise threshold must be finite and nonnegative.")
        self.identification_config()
        validate_xcms_options(self.centwave_settings())

    def identification_config(self):
        return IdentificationConfig(precursor_ppm=self.precursor_ppm, precursor_da=self.precursor_da,
            fragment_ppm=self.fragment_ppm, fragment_da=self.fragment_da,
            min_total_score=self.min_total_score, top_n=self.top_n, acidic_weights=self.acidic_weights)


class RscriptUnavailable(RuntimeError):
    """No R installation was found during automatic discovery."""


def find_rscript(selected: Path | None = None) -> Path:
    if selected is not None:
        if not selected.is_file():
            raise FileNotFoundError(f"Rscript not found: {selected}")
        return selected.resolve()
    if os.environ.get("SPHINGOLIPID_XCMS_UNAVAILABLE"):
        raise RscriptUnavailable(os.environ["SPHINGOLIPID_XCMS_UNAVAILABLE"])
    executable = shutil.which("Rscript")
    if executable:
        return Path(executable).resolve()
    if os.name == "nt":
        root = Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "R"
        candidates = list(root.glob("R-*/bin/Rscript.exe")) + list(root.glob("R-*/bin/x64/Rscript.exe"))
        if candidates:
            return max(candidates, key=lambda path: path.stat().st_mtime_ns)
    raise RscriptUnavailable("Rscript was not found. Install R and add Rscript to PATH for peak detection.")


def _ms2_only(path, logger, reason):
    logger.warning("%s: XCMS unavailable. %s Continuing with MS/MS only, without peak areas.", path.name, reason)
    return pd.DataFrame(columns=FEATURE_COLUMNS), dict(
        algorithm="MS/MS only", xcms_unavailable=reason, detected_peak_count=0)


def run_xcms(path: Path, config: UntargetedConfig, work: Path, logger: logging.Logger):
    """Run one file serially; never align, fill or infer features from MS2."""
    from pyteomics import mzml

    work.mkdir(parents=True, exist_ok=True)
    mode = "positive scan" if config.polarity == "+" else "negative scan"
    with mzml.MzML(str(path), use_index=False, decode_binary=False) as reader:
        has_survey = any(scan.get("ms level") == 1 and mode in scan
                         and int(scan.get("defaultArrayLength", 1)) > 0 for scan in reader)
    if not has_survey:
        logger.info("No same-polarity MS1 scans in %s. Searching MS/MS only.", path.name)
        return pd.DataFrame(columns=FEATURE_COLUMNS), dict(
            algorithm="MS/MS only", ms1_scan_count=0, detected_peak_count=0)
    try:
        executable = find_rscript(config.rscript_path)
    except RscriptUnavailable as exc:
        return _ms2_only(path, logger, str(exc))
    request = work / "request.json"
    output, metadata = work / "chromatographic_peaks.csv", work / "xcms_versions.json"
    values = {key: getattr(config, key) for key in (
        "precursor_ppm", "peakwidth_min", "peakwidth_max", "noise", "snthresh", "polarity")}
    values.update(config.centwave_settings())
    values.update(input=str(path), output=str(output), metadata=str(metadata))
    payload = json.dumps(values, ensure_ascii=True)
    request.write_text(payload, encoding="utf-8")
    script = Path(str(files("sphingolipid_toolkit").joinpath("r", "xcms_centwave.R")))
    # Rscript on Windows can misinterpret a Unicode configuration *filename*
    # before jsonlite opens it. Send ASCII-escaped JSON through standard input;
    # the decoded source/output paths retain their actual Unicode identity.
    command = [str(executable), "--vanilla", str(script), "--stdin"]
    logger.info("Detecting MS1 peaks with XCMS: %s", path.name)
    options = {}
    if os.name == "nt":
        # R rejects spaces in R_TempDir. Use the private per-file scratch directory.
        options.update(creationflags=subprocess.CREATE_NO_WINDOW, cwd=work,
                       env=dict(os.environ, TMPDIR=".", TMP=".", TEMP="."))
    tail = []
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding="utf-8", errors="replace", **options) as process:
        try:
            process.stdin.write(payload)
            process.stdin.close()
        except BrokenPipeError:
            pass  # Read the actual R/package error below before reporting it.
        for line in process.stdout:
            text = line.rstrip()
            if text:
                tail.append(text)
                tail = tail[-25:]
                logger.info("XCMS: %s", text)
        status = process.wait()
    if status == 42:
        missing = next((line.removeprefix("MISSING_R_PACKAGES=").strip() for line in tail
                        if line.startswith("MISSING_R_PACKAGES=")), None)
        if missing:
            return _ms2_only(path, logger, f"Missing R packages: {missing}.")
    if status:
        raise RuntimeError("XCMS peak detection failed:\n" + "\n".join(tail))
    if not output.is_file() or not metadata.is_file():
        raise RuntimeError("XCMS did not produce a complete peak table and run metadata.")
    frame = pd.read_csv(output, encoding="utf-8-sig")
    return normalize_xcms_features(frame, path, config.polarity), json.loads(metadata.read_text(encoding="utf-8"))


FEATURE_COLUMNS = ["source_file", "source_path", "polarity", "xcms_peak_id", "feature_mz",
    "mz_min", "mz_max", "xcms_rt_min", "rt_min", "rt_max", "peak_area", "xcms_peak_height", "snr"]


def normalize_xcms_features(frame: pd.DataFrame, path: Path, polarity: str) -> pd.DataFrame:
    mapping = {"mz": "feature_mz", "mzmin": "mz_min", "mzmax": "mz_max", "rt": "xcms_rt_min",
               "rtmin": "rt_min", "rtmax": "rt_max", "into": "peak_area", "maxo": "xcms_peak_height", "sn": "snr"}
    if not {"xcms_peak_id", *mapping}.issubset(frame):
        raise ValueError("The XCMS peak table lacks required peak IDs or measurements.")
    frame = frame.copy().rename(columns=mapping)
    if frame.xcms_peak_id.isna().any() or frame.xcms_peak_id.duplicated().any():
        raise ValueError("XCMS peak IDs are missing or duplicated.")
    for name in mapping.values():
        frame[name] = pd.to_numeric(frame[name], errors="raise")
    required = frame[["feature_mz", "mz_min", "mz_max", "xcms_rt_min", "rt_min", "rt_max", "peak_area", "xcms_peak_height"]]
    if not np.isfinite(required.to_numpy()).all():
        raise ValueError("XCMS returned non-finite peak measurements.")
    # centWave can report its nominal RT outside the integrated interval.
    # Preserve it for audit and measure the actual apex within the peak bounds.
    if ((frame.mz_min > frame.feature_mz) | (frame.feature_mz > frame.mz_max) |
        (frame.rt_min > frame.rt_max) |
        (frame.mz_min <= 0) | (frame.rt_min < 0) | (frame.peak_area < 0) | (frame.xcms_peak_height < 0)).any():
        raise ValueError("XCMS returned invalid peak boundaries or intensities.")
    for name in ("xcms_rt_min", "rt_min", "rt_max"):
        frame[name] /= 60.0
    frame["source_file"], frame["source_path"], frame["polarity"] = path.name, str(path.resolve()), polarity
    return frame[FEATURE_COLUMNS].reset_index(drop=True)


def measure_local_apices(features: pd.DataFrame, path: Path, polarity: str, *,
                         roi_ppm: float = 10., peakwidth=(5., 60.)) -> pd.DataFrame:
    """Measure EIC maxima inside the actual XCMS mass/time bounds, streaming MS1."""
    from pyteomics import mzml
    from .targeted_mzml_pipeline import _extract_scan_rt
    result = features.copy()
    result["apex_rt_min"] = np.nan
    result["apex_mz"] = np.nan
    result["apex_intensity"] = np.nan
    result["apex_native_scan_id"] = ""
    if result.empty:
        return result
    overlaps = OverlapReview(features, roi_ppm)
    starts = result.rt_min.to_numpy()
    ends = result.rt_max.to_numpy()
    mass_min, mass_max = result.mz_min.to_numpy(), result.mz_max.to_numpy()
    # Work in positional arrays to avoid changing the DataFrame on every
    # higher centroid. Keep the first measured maximum on intensity ties.
    maximum = np.zeros(len(result))
    apex_rt = np.full(len(result), np.nan)
    apex_mz = np.full(len(result), np.nan)
    apex_scan = np.full(len(result), "", dtype=object)
    # Include only XCMS CSV roundtrip error at the measured mass boundaries.
    epsilon = np.maximum(np.abs(mass_max) * 2e-14, 1e-12)
    lower, upper = mass_min - epsilon, mass_max + epsilon
    with mzml.MzML(str(path), decode_binary=True) as reader:
        for raw in reader:
            if raw.get("ms level") != 1 or ("positive scan" if polarity == "+" else "negative scan") not in raw:
                continue
            rt = _extract_scan_rt(raw)
            if rt is None:
                continue
            active = np.flatnonzero((starts <= rt) & (rt <= ends))
            if not len(active):
                continue
            masses = np.asarray(raw.get("m/z array", []), dtype=float)
            intensities = np.asarray(raw.get("intensity array", []), dtype=float)
            valid = np.isfinite(masses) & np.isfinite(intensities) & (intensities > 0)
            masses, intensities = masses[valid], intensities[valid]
            order = np.argsort(masses, kind="stable")
            masses, intensities = masses[order], intensities[order]
            overlaps.observe(rt, masses, intensities, str(raw.get("id", "")))
            starts_mz = np.searchsorted(masses, lower[active], side="left")
            stops_mz = np.searchsorted(masses, upper[active], side="right")
            for index, left, right in zip(active, starts_mz, stops_mz):
                if left >= right:
                    continue
                observed = intensities[left:right]
                intensity = float(observed.sum())
                if intensity > maximum[index]:
                    maximum[index] = intensity
                    apex_rt[index] = rt
                    apex_mz[index] = float(np.dot(masses[left:right], observed) / intensity)
                    apex_scan[index] = str(raw.get("id", ""))
    result["apex_rt_min"] = apex_rt
    result["apex_mz"] = apex_mz
    result["apex_intensity"] = np.where(maximum > 0, maximum, np.nan)
    result["apex_native_scan_id"] = apex_scan
    return overlaps.apply(result, peakwidth)


def match_local_feature(features: pd.DataFrame, spectrum, ppm: float | None, da: float | None = None) -> int | None:
    """Require a measured local peak and a qualified measured preceding MS1."""
    refinement = spectrum.metadata.get("precursor_refinement", {})
    if not refinement.get("ms1_mz") or not refinement.get("ms1_native_id"):
        return None
    if refinement.get("status") != "confirmed":
        return None
    # A DDA cycle belongs to its survey. An explicit older spectrumRef is
    # evidence for precursor refinement, not for assigning the last MS1 peak.
    previous = spectrum.metadata.get("previous_ms1_native_id", refinement["ms1_native_id"])
    if previous != refinement["ms1_native_id"] or refinement.get("ms1_rt_seconds") is None:
        return None
    parent_rt = refinement["ms1_rt_seconds"] / 60.0
    if not (math.isfinite(spectrum.rt_minutes) and 0 <= parent_rt <= spectrum.rt_minutes + 1e-9):
        return None
    mz = float(spectrum.precursor_mz)
    error = (features.feature_mz - mz).abs()
    tolerance = da if da is not None else features.feature_mz * ppm * 1e-6
    # Only allow numerical round-off from the seconds/minutes CSV round trip.
    eligible = features.loc[(error <= tolerance) & (features.rt_min <= parent_rt + 1e-9) &
        (parent_rt <= features.rt_max + 1e-9) & features.apex_rt_min.notna() &
        features.source_path.eq(str(Path(spectrum.metadata["source"]).resolve())) &
        features.polarity.eq(spectrum.polarity)]
    if eligible.empty:
        return None
    # Two overlapping XCMS boundaries do not establish which local peak was
    # fragmented. Avoid assigning one scan twice or inventing a peak identity.
    if len(eligible) != 1:
        return None
    return int(eligible.index[0])


def select_feature_annotations(matches: pd.DataFrame) -> pd.DataFrame:
    """Retain one best acquired spectrum per local peak; keep its native ranking."""
    if matches.empty:
        return matches.copy()
    # Missing IDs cannot be grouped as one artificial chromatographic peak.
    matches = matches.loc[matches.xcms_peak_id.notna()]
    if matches.empty:
        return matches.copy()
    keys = ["source_path", "polarity", "xcms_peak_id"]
    # Select the acquisition by its strongest native-ranked result. Do not
    # combine fragments, average scores, rerank candidates or mix acquisitions.
    first = matches.loc[matches.groupby(keys + ["native_scan_id"], sort=False, dropna=False).cumcount().eq(0)]
    ordered = first.sort_values(["total_score", "matched_fragment_count"], ascending=[False, False], kind="stable")
    chosen = ordered.drop_duplicates(keys)[keys + ["native_scan_id"]]
    selected = matches.merge(chosen.assign(_chosen=True), on=keys + ["native_scan_id"], how="left", sort=False)
    return selected.loc[selected._chosen.eq(True)].drop(columns="_chosen").reset_index(drop=True)


def run_untargeted(config: UntargetedConfig, logger=None) -> Path:
    """Extract measured MS1 features, identify their acquired MS2, export XLSX."""
    logger = logger or logging.getLogger(__name__)
    for path in config.mzml_files:
        if not path.is_file():
            raise FileNotFoundError(f"Missing mzML file: {path}")
    if config.output_file.exists() and not config.output_file.is_file():
        raise ValueError("Choose an .xlsx output workbook.")
    if config.output_file in protected_library_paths(config):
        raise ValueError("The output file cannot overwrite the identification library.")
    library_path(config.polarity)
    config.output_file.parent.mkdir(parents=True, exist_ok=True)
    frames, all_rows, input_metadata, audits = [], [], [], []
    identification = config.identification_config()
    logger.info("Validating inputs: %s mzML files, no target table", len(config.mzml_files))
    with TemporaryDirectory(prefix=".sphingolipid_xcms_", dir=config.output_file.parent) as temporary:
        with SphingolipidIdentifier(identification) as identifier:
            for number, path in enumerate(config.mzml_files, 1):
                work = Path(temporary) / str(number)
                features, versions = run_xcms(path, config, work, logger)
                if not features.empty:
                    logger.info("Measuring MS1 peak apices: %s", path.name)
                detected = len(features)
                features = measure_local_apices(
                    features, path, config.polarity, roi_ppm=config.centwave_settings()["xcms_roi_ppm"],
                    peakwidth=(config.peakwidth_min, config.peakwidth_max))
                versions["resolved_overlap_pairs"] = detected - len(features)
                if detected > len(features):
                    logger.info("%s: resolved %d overlapping peak pairs", path.name, detected - len(features))
                feature_columns = list(features.columns)
                features["qualified_ms2_count"] = 0
                features["identified_ms2_count"] = 0
                logger.info("Matching acquired MS2: %s", path.name)
                unlinked_hits = 0
                for spectrum in iter_prepared_mzml(path, identification.min_relative_intensity, polarity=config.polarity):
                    if spectrum.polarity != config.polarity:
                        continue
                    refinement = spectrum.metadata.get("precursor_refinement", {})
                    index = None if features.empty else match_local_feature(features, spectrum, config.precursor_ppm, config.precursor_da)
                    if refinement.get("status") != "confirmed":
                        association = "no_confirmed_ms1"
                    elif versions.get("xcms_unavailable"):
                        association = "xcms_unavailable"
                    elif features.empty:
                        association = "no_local_features"
                    else:
                        association = "no_unique_local_peak"
                    audit = dict(source_file=path.name, source_path=str(path), polarity=spectrum.polarity,
                        native_scan_id=spectrum.metadata.get("native_scan_id", ""),
                        ms2_rt_min=spectrum.rt_minutes, precursor_mz=spectrum.precursor_mz,
                        precursor_mz_raw=refinement.get("raw_mz"),
                        preceding_ms1_native_id=refinement.get("ms1_native_id"),
                        ms1_status=refinement.get("status"), xcms_peak_id=None,
                        association_status=association, passing_candidate_count=0)
                    audits.append(audit)
                    # Score each acquisition once. Peak linkage is only needed for quantitation.
                    rows = identifier.score_spectrum(spectrum)
                    audit["passing_candidate_count"] = len(rows)
                    if index is not None:
                        audit.update(xcms_peak_id=features.loc[index, "xcms_peak_id"], association_status="linked")
                        features.loc[index, "qualified_ms2_count"] += 1
                        if rows:
                            features.loc[index, "identified_ms2_count"] += 1
                    if not rows:
                        continue
                    if index is None:
                        unlinked_hits += 1
                        feature_data = dict.fromkeys(feature_columns)
                        feature_data.update(source_file=path.name, source_path=str(path), polarity=spectrum.polarity)
                    else:
                        feature_data = features.loc[index, feature_columns].to_dict()
                    for row in rows:
                        row.update(feature_data, native_scan_id=audit["native_scan_id"],
                                   association_status=audit["association_status"],
                                   feature_source="xcms" if index is not None else "ms2_only",
                                   collision_energy=spectrum.metadata.get("collision_energy"))
                    all_rows.extend(rows)
                logger.info("%s: %s identified MS/MS scans without a unique XCMS peak retained in spectrum_matches",
                            path.name, unlinked_hits)
                features["annotation_status"] = np.where(features.identified_ms2_count > 0, "identified",
                    np.where(features.qualified_ms2_count > 0, "no_passing_ms2_candidate", "no_qualified_local_ms2"))
                frames.append(features)
                entry = {"source_file": path.name, "source_path": str(path), "size_bytes": path.stat().st_size, **versions}
                entry["unlinked_identified_ms2_count"] = unlinked_hits
                input_metadata.append(entry)
                logger.info("File completed: %s, %s features, %s identified features", path.name, len(features),
                            int(features.identified_ms2_count.gt(0).sum()))
                if config.save_intermediate:
                    intermediate = config.output_file.parent / (config.output_file.stem + "_xcms") / str(number)
                    intermediate.mkdir(parents=True, exist_ok=True)
                    for artifact in work.iterdir():
                        shutil.copy2(artifact, intermediate / artifact.name)
                    features.to_csv(intermediate / "measured_features.csv", index=False, encoding="utf-8-sig")
    matches = compatible_frame(all_rows)
    features = pd.concat(frames, ignore_index=True)
    isotope_status = "No MS/MS annotations"
    if not matches.empty:
        matches["signal_intensity"] = matches["apex_intensity"]
        matches["Abund"] = matches["apex_intensity"]
        logger.info("Checking coeluting MS1 parent ions and isotopes")
        isotope_status = annotate_ms1(matches, config, logger, features=features)
    annotations = select_feature_annotations(matches)
    settings = {key: str(value) if isinstance(value, Path) else json.dumps(value, default=str) if isinstance(value, tuple) else value
                for key, value in asdict(config).items()}
    from . import __version__
    settings.update(config.centwave_settings())
    settings.update(application="SphinGOlipID", version=__version__, engine_revision=ENGINE_REVISION,
        min_relative_intensity=identification.min_relative_intensity, feature_detection="XCMS centWave",
        rt_units="minutes (peakwidth is seconds)", feature_grouping="per file; alignment and XCMS gap filling on merged multi-file export",
        gap_filling="ChromPeakAreaParam(minMzWidthPpm=10); eligible missing MS1 areas only",
        xcms_workers=1, unlinked_identified_ms2_count=sum(entry["unlinked_identified_ms2_count"] for entry in input_metadata),
        centwave_parameters_json=next((item["centwave_parameters_json"] for item in input_metadata
                                       if "centwave_parameters_json" in item), None),
        feature_rt_link="confirmed preceding same-polarity MS1 within inclusive peak bounds",
        isf_screen_version=SCREEN_VERSION, isotope_screen=isotope_status,
        isf_screen="same-adduct MS1 EICs around a peak or MS/MS acquisition, ±0.13 min, apex distance ≤2 s, Pearson r ≥0.90; flags only",
        ms2_selection="all passing acquisitions in spectrum_matches; best linked acquisition per peak in annotations")
    unavailable = {item["xcms_unavailable"] for item in input_metadata if item.get("xcms_unavailable")}
    if unavailable:
        settings["xcms_unavailable"] = " ".join(sorted(unavailable))
    if all(item.get("algorithm") == "MS/MS only" for item in input_metadata):
        settings.update(feature_detection="MS/MS only", xcms_workers=0, feature_grouping="disabled",
                        gap_filling="disabled", feature_rt_link="disabled",
                        ms2_selection="all passing acquisitions in spectrum_matches")
    elif unavailable:
        settings["feature_detection"] = "XCMS centWave where available (see input_files)"
    manifest = json.loads(Path(str(files("sphingolipid_toolkit").joinpath("data", "library_revision.json"))).read_text(encoding="utf-8"))
    settings["library_revision_json"] = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
    logger.info("Exporting results: %s", config.output_file)
    write_identification_workbook({"annotations": annotations, "features": features,
        "spectrum_matches": matches, "spectrum_audit": pd.DataFrame(audits, columns=[
            "source_file", "source_path", "polarity", "native_scan_id", "ms2_rt_min", "precursor_mz", "precursor_mz_raw",
            "preceding_ms1_native_id", "ms1_status", "xcms_peak_id", "association_status", "passing_candidate_count"]),
        "parameters": pd.DataFrame(settings.items(), columns=["parameter", "value"]),
        "input_files": pd.DataFrame(input_metadata)}, config.output_file)
    logger.info("Untargeted analysis completed: %s features; %s annotated features", len(features),
        int(features.identified_ms2_count.gt(0).sum()))
    return config.output_file
