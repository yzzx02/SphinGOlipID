"""Migrate the two indexed libraries to self-contained, mass-ordered MSP files.

Run the source and index steps for each polarity, then run verify both to
produce library_revision.json before installing.
Source is a directory containing the pre-migration SQLite files and manifest.
"""

from __future__ import annotations

import argparse
from collections import Counter
from contextlib import closing
from dataclasses import replace
from functools import lru_cache
import gzip
import hashlib
import heapq
from itertools import zip_longest
import json
from pathlib import Path
import re

from sphingolipid_toolkit._vendor.lipidgate.ms2 import indexed_library as idx
from sphingolipid_toolkit._vendor.lipidgate.ms2.library import (
    LIBRARY_CACHE_VERSION,
    iter_standard_msp_records,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_complex_ceramide import (
    acyl_loss_label,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.provenance import (
    code_fingerprint,
    sha256,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.sphingolipid_naming import (
    canonicalize_multichain_sphingolipid_name,
)
from sphingolipid_toolkit.backbone_support import BACKBONE_ION

REVISION = "sphingolipid-integrity-20261212"
COUNTS = {"positive": 753576, "negative": 348895}
H, N, O, P, S = (
    1.00782503223,
    14.00307400443,
    15.99491461957,
    30.97376199842,
    31.9720711744,
)
ELECTRON = 0.0005485799090441
WATER = 2 * H + O
PROTON = H - ELECTRON
MASS = dict(C=12.0, H=H, N=N, O=O, P=P, S=S)
# Net residues after condensation, only for classes needing formula repair.
HEAD = {
    "Cer": "",
    "SPB": "",
    "SM": "C5H12NO3P",
    "ASM": "C5H12NO3P",
    "Cer1P": "HPO3",
    "PE-Cer": "C2H6NO3P",
    "PI-Cer": "C6H11O8P",
    "Hex-IPC": "C12H21O13P",
    "HexCer": "C6H10O5",
    "AHexCer": "C6H10O5",
    "Hex3Cer": "C18H30O15",
    "SHexCer": "C6H10O8S",
}
for cls, count in {"GM1": 1, "GD1a": 2, "GD1b": 2, "GT1b": 3, "GQ1b": 4}.items():
    HEAD[cls] = "C26H43NO20" + count * "C11H17NO8"


@lru_cache(None)
def atoms(formula):
    result = Counter()
    for symbol, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        result[symbol] += int(count or 1)
    return result


@lru_cache(None)
def neutral_mass(formula):
    return sum(MASS[k] * n for k, n in atoms(formula).items())


def composition(cls, name):
    """Calculate the neutral lipid from its base, acyls and bound head."""
    head = HEAD[cls.removesuffix("+O")]
    parts = re.findall(r"(O-|[mdth]?)(\d+):(\d+)", name[len(cls) :])
    carbon = sum(int(c) for _, c, _ in parts)
    db = sum(int(u) for _, _, u in parts)
    oxygen = {"m": 1, "d": 2, "t": 3}[parts[0][0]]
    oxygen += int("(OH)" in name) + sum(p == "h" for p, _, _ in parts)
    condensations = int(cls != "SPB") + sum(p == "O-" for p, _, _ in parts)
    base = Counter(
        C=carbon,
        H=2 * carbon + 3 - 2 * db - 2 * condensations,
        N=1,
        O=oxygen + condensations,
    )
    base.update(atoms(head))
    return "".join(k + (str(base[k]) if base[k] != 1 else "") for k in MASS if base[k])


def sl_channel(name, mh, mz):
    _, (length, db) = re.findall(r"(\d+):(\d+)", name)
    ketene = 12 * int(length) + 2 * (int(length) - int(db)) * H + 2 * O - WATER
    losses = {
        "M-H-ketene": ketene,
        "M-H-ketene-NH3": ketene + N + 3 * H,
        "M-H-CH4O4S": 12 + 4 * H + 4 * O + S,
    }
    matches = [label for label, loss in losses.items() if abs(mh - loss - mz) <= 0.002]
    if len(matches) != 1:
        raise ValueError((name, mh, mz))
    return matches[0]


def coalesce(peaks):
    """Retain all interpretations of one centroid, without merging nearby peaks."""
    merged = {}
    for peak in peaks:
        old = merged.get(peak.mz)
        if old is not None:
            aliases = dict.fromkeys((old.name + " | " + peak.name).split(" | "))
            # A chain assignment takes precedence over an optional alias.
            primary = peak if peak.fragment_type.startswith("Diagnostic_") else old
            peak = replace(
                primary,
                name=" | ".join(aliases),
                intensity=max(old.intensity, peak.intensity),
            )
        merged[peak.mz] = peak
    return list(merged.values())


def repair(record):
    cls, adduct = record.compound_class, record.adduct
    negative = adduct.endswith("-")
    name = record.lipid_chain_name
    formula = record.formula
    if negative and cls in {"PI-Cer+O", "PE-Cer+O"}:
        name = canonicalize_multichain_sphingolipid_name(name, cls)
    elif negative and cls in {"PI-Cer", "PE-Cer"}:
        name = re.sub(r"\((\d+:\d+);2O/", r"(d\1/", name)
    if not formula or formula == "H2O" or cls == "Hex-IPC":
        formula = composition(cls, name)
    mz = record.precursor_mz
    if cls == "Hex-IPC":
        mz = round(neutral_mass(formula) + (-PROTON if negative else PROTON), 8)
    elif adduct == "[M+CH3COO]-" and not record.formula:
        mz = round(neutral_mass(formula) + 24 + 3 * H + 2 * O + ELECTRON, 8)
    shift = mz - record.precursor_mz
    peaks = []
    for peak in record.fragments:
        label = peak.name
        mass = peak.mz
        if label == adduct and shift:
            mass = mz
        elif cls == "Hex-IPC":
            if label.startswith(("M-", "[M-")):
                mass = round(mass + WATER, 8)
            elif label == "[C12H20O12P]-":
                label = "[C12H20O13P]-"
        elif cls == "AHexCer":
            if negative:
                label = label.partition("; ")[0]
                if label.startswith("[M-H-(C6H5O6-RC=O)]-"):
                    label = "[Cer-H]-"
                if label == "[M-H]-":
                    peak = replace(peak, fragment_type="Common", required_group=None)
            else:
                label = acyl_loss_label(adduct, label)
        elif cls == "PE-Cer" and not negative and label == "M-141+Na":
            continue
        elif cls == "SM" and label == "M+Na-C5H16NO5PNa":
            label = "M+Na-C5H15NO5PNa"
        elif cls == "SHexSPB" and label == "Z0":
            label = "M+H-SO3"
        elif negative and cls in {"SL", "SL+O"}:
            if label == "[HSO3]-":
                mass = round(H + S + 3 * O + ELECTRON, 4)
            elif label.startswith("SL chain fragment("):
                label = sl_channel(name, mz, mass)
        elif negative and cls in {"PE-Cer", "PI-Cer", "PE-Cer+O", "PI-Cer+O"}:
            label = label.replace("M-H-(ROOH)", "M-H-(RCOOH)")
            if cls.endswith("+O") and label in {
                "Ceramide fragment W",
                "Ceramide fragment X",
            }:
                label += "-O"
        peaks.append(
            peak
            if label == peak.name and mass == peak.mz
            else replace(peak, name=label, mz=mass)
        )
    if len({f.mz for f in peaks}) != len(peaks):
        peaks = coalesce(peaks)
    if not peaks or len(set(f.name for f in peaks)) != len(peaks):
        raise ValueError((record.record_id, name, peaks))
    return replace(
        record, formula=formula, precursor_mz=mz, lipid_chain_name=name, fragments=peaks
    )


def blocks(path):
    with closing(idx._readonly_connection(path)) as db:
        metadata = idx._read_metadata(db)
        for (payload,) in db.execute("SELECT payload FROM blocks ORDER BY block_id"):
            yield from idx._decode_block(payload, metadata)


def ordered(source):
    # Only acetate and Hex-IPC masses increase. Retain the original order for ties.
    pending = []
    for index, record in enumerate(blocks(source)):
        while pending and pending[0][0] < record.precursor_mz:
            yield heapq.heappop(pending)[2]
        fixed = repair(record)
        if fixed.precursor_mz < record.precursor_mz:
            raise ValueError(record.record_id)
        heapq.heappush(pending, (fixed.precursor_mz, index, fixed))
    while pending:
        yield heapq.heappop(pending)[2]


def encode(record):
    codes = {None: "-", "hg": "H", "fah": "F"}
    lines = [
        f"Name: {record.lipid_chain_name}",
        f"PrecursorMZ: {record.precursor_mz}",
        f"PrecursorType: {record.adduct}",
        f"CompoundClass: {record.compound_class}",
        f"Formula: {record.formula}",
        f"Comment: MS1_name={record.lipid_name};polarity={record.polarity}",
        "SpectrumFormat: SphinGOlipID-1",
        f"RecordID: {record.record_id}",
        "FragmentGroups: " + "".join(codes[f.required_group] for f in record.fragments),
    ]
    if record.metadata:
        lines.append(
            "RecordMetadata: "
            + json.dumps(
                record.metadata,
                ensure_ascii=False,
                sort_keys=True,
                separators=(",", ":"),
            )
        )
    lines.append(f"Num Peaks: {len(record.fragments)}")
    for f in record.fragments:
        if f.weight != 1 or '"' in f.name or '"' in f.fragment_type:
            raise ValueError(f)
        lines.append(f'{f.mz} {f.intensity} "{f.name}" "{f.fragment_type}"')
    return ("\n".join(lines) + "\n\n").encode("utf-8")


def export(source, path, polarity):
    stats, optional = Counter(), Counter()
    digest = hashlib.sha256()
    with (
        path.open("xb") as raw,
        gzip.GzipFile(
            filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=6
        ) as out,
    ):
        for num, r in enumerate(ordered(source), 1):
            data = encode(r)
            digest.update(data)
            out.write(data)
            stats[r.compound_class] += 1
            if BACKBONE_ION in r.fragments:
                optional[r.compound_class] += 1
            if num % 100000 == 0:
                print(polarity, num, flush=True)
    if num != COUNTS[polarity]:
        raise ValueError(num)
    section = dict(
        raw_class_counts=dict(sorted(stats.items())),
        raw_content_sha256=digest.hexdigest(),
        source_bytes=path.stat().st_size,
        source_sha256=sha256(path),
        previous_index_sha256=sha256(source),
    )
    if optional:
        section["optional_backbone_ion"] = dict(
            mz=BACKBONE_ION.mz,
            name=BACKBONE_ION.name,
            msp_records=dict(sorted(optional.items())),
            indexed_records=dict(sorted(optional.items())),
        )
    return section


def migrate(step, mode, base, dest):
    if base.resolve() == dest.resolve():
        raise ValueError("The migration requires a separate destination directory")
    dest.mkdir(parents=True, exist_ok=True)
    name = "sphingolipid_" + mode
    msp = dest / (name + ".msp.gz")
    bank = dest / (name + ".sqlite")
    old = base / bank.name
    manifest = json.loads((base / "library_revision.json").read_text(encoding="utf8"))[
        mode
    ]
    stats = dest / (name + ".json")
    if step == "source":
        if (
            manifest.get("revision") == REVISION
            or sha256(old) != manifest["index_sha256"]
        ):
            raise ValueError("Wrong source library")
        section = export(old, msp, mode)
        section["upstream_reference"] = manifest["upstream_reference"]
    else:
        section = json.loads(stats.read_text(encoding="utf8"))
        if sha256(msp) != section["source_sha256"]:
            raise ValueError("MSP changed")
        if step == "index":
            identity = dict(
                version=LIBRARY_CACHE_VERSION,
                revision=REVISION,
                source_sha256=section["source_sha256"],
                previous_index_sha256=section["previous_index_sha256"],
                rules_sha256=code_fingerprint(Path(idx.__file__).parent),
            )
            meta = idx.write_streaming_library_index(
                bank, iter_standard_msp_records(msp), identity
            )
            section.update(
                metadata=meta,
                revision=REVISION,
                index_bytes=bank.stat().st_size,
                index_sha256=sha256(bank),
            )
        else:
            if (
                sha256(bank) != section["index_sha256"]
                or idx.prebuilt_index_path(bank) != bank
            ):
                raise ValueError("Index changed")
            for number, (a, b) in enumerate(
                zip_longest(iter_standard_msp_records(msp), blocks(bank)), 1
            ):
                if a != b:
                    raise ValueError((number, a, b))
            if number != COUNTS[mode] or number != sum(
                section["raw_class_counts"].values()
            ):
                raise ValueError(number)
            if (
                section.pop("source_sha256") != section["metadata"]["source_sha256"]
                or section["previous_index_sha256"] != manifest["index_sha256"]
                or section["revision"] != REVISION
                or section["metadata"]["rules_sha256"]
                != code_fingerprint(Path(idx.__file__).parent)
            ):
                raise ValueError("Incompatible manifest")
            print(mode, number, "identical records")
            return section
    stats.write_text(json.dumps(section, indent=2) + "\n", encoding="utf8")
    print(mode, step, "complete")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["source", "index", "verify"])
    parser.add_argument("mode", choices=[*COUNTS, "both"])
    parser.add_argument("baseline", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    modes = COUNTS if args.mode == "both" else [args.mode]
    sections = {
        m: migrate(args.step, m, args.baseline, args.destination) for m in modes
    }
    if args.mode == "both" and args.step == "verify":
        path = args.destination / "library_revision.json"
        path.write_text(
            json.dumps(sections, indent=2, ensure_ascii=False) + "\n",
            encoding="utf8",
            newline="\n",
        )


if __name__ == "__main__":
    main()
