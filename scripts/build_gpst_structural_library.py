"""Rebuild the latest positive library with reviewed GD1 and GM3 evidence."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path

from build_headgroup_library import PEAK
from extend_verified_modified_sphingoid_library import rebuild_verified_index
from sphingolipid_toolkit.engine import ENGINE_REVISION
from sphingolipid_toolkit._vendor.lipidgate.ms2.headgroup_core import (
    GD1_LINKAGE_ADDUCT, GD1_LINKAGE_HG, curate_gd1_linkage,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.models import FragmentRecord
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_gm3 import (
    B1_NAME, B_IONS, HG_LOSSES, PROTON, WATER, PositiveGm3,
)


ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "config/positive_gpst_structure_evidence_20261209.json"
GM3_ADDUCT = "[M+2H]2+"
GM3_BACKBONE = ("M+H-C11H17NO8-2Hex", "M+H-C11H17NO8-2Hex-H2O")
GM3_NEUAC = (B1_NAME, "[Neu5Ac+H-2H2O]+")
GM3_LCB = ("LCB-H2O", "LCB-2H2O")


def encode_fragments(fragments):
    return b"\n".join(f'{f.mz:.6f} {f.intensity:.2f} "{f.name}" "{f.fragment_type}"'.encode("utf8")
                      for f in sorted(fragments, key=lambda f: f.mz))


def gm3_block(entry, dataset, precursor_ppm, product_ppm):
    model = PositiveGm3(*entry["chain"])
    if (entry["class"], entry["name"], entry["formula"], entry["adduct"]) != (
        "GM3", model.name, model.formula, GM3_ADDUCT,
    ):
        raise ValueError("Unexpected GM3 composition or adduct")
    mz = (model.precursor_mz + PROTON) / 2
    products = {
        **{name: (model.precursor_mz - HG_LOSSES[name], "Diagnostic_HG") for name in GM3_BACKBONE},
        **{name: (B_IONS[name], "Diagnostic_B") for name in GM3_NEUAC},
        GM3_LCB[0]: (model.lcb_2h2o_mz + WATER, "LCB碎片"),
        GM3_LCB[1]: (model.lcb_2h2o_mz, "LCB碎片"),
        GM3_ADDUCT: (mz, "Precursor Ion"),
    }
    spectrum = entry["evidence"]
    if spectrum["charge"] != 2 or abs(spectrum["measured_precursor_mz"] / mz - 1) > precursor_ppm * 1e-6:
        raise ValueError("Reviewed GM3 precursor does not match")
    hits = spectrum["products"]
    observed = set()
    for name, hit in hits.items():
        mass = products[name][0]
        minimum = .01 if name in GM3_LCB else .002
        if hit["mz"] in observed or abs(hit["mz"] / mass - 1) > product_ppm * 1e-6:
            raise ValueError(f"Reviewed GM3 product m/z differs for {name}")
        if not minimum <= hit["relative_intensity"] <= 1.:
            raise ValueError(f"Reviewed GM3 product abundance differs for {name}")
        observed.add(hit["mz"])
    if any(hits.keys().isdisjoint(group) for group in (GM3_BACKBONE, GM3_NEUAC, GM3_LCB)):
        raise ValueError("GM3 requires a Cer product, NeuAc and independent LCB evidence")
    lines = [
        f"Name: {model.name}", f"PrecursorMZ: {mz:.8f}", f"PrecursorType: {GM3_ADDUCT}",
        "CompoundClass: GM3", f"Formula: {model.formula}",
        f"Comment: MS1_name={model.species_name};polarity=+",
        f"LibraryRevision: {ENGINE_REVISION}",
        f"Source: {dataset}, {spectrum['file']}, MS1 {spectrum['ms1_scan']}, MS/MS {spectrum['ms2_scan']}",
        "SpectrumOrigin: theoretical product masses with measured class and chain evidence",
        f"Num Peaks: {len(products)}",
    ]
    return ("\n".join(lines) + "\n").encode("utf8") + encode_fragments(
        FragmentRecord(value, name, role) for name, (value, role) in products.items()
    )


def reviewed_blocks():
    evidence = json.loads(EVIDENCE.read_bytes())
    entries = evidence["entries"]
    identities = {(e["class"], e["name"], e["formula"], e["adduct"]) for e in entries}
    if len(identities) != len(entries):
        raise ValueError("Duplicate curated GPST references")
    blocks = [gm3_block(e, evidence["dataset"], evidence["precursor_tolerance_ppm"],
                        evidence["product_tolerance_ppm"]) for e in entries]
    return blocks, identities


def revise_linkage_block(block, cls):
    header, separator, peak_data = block.partition(b"Num Peaks: ")
    count, newline, raw_fragments = peak_data.partition(b"\n")
    lines = raw_fragments.splitlines()
    if not separator or not newline or len(lines) != int(count):
        raise ValueError(f"Invalid MSP peak count for {cls}")
    fragments = []
    for line in lines:
        match = PEAK.fullmatch(line)
        if match is None:
            raise ValueError(f"Invalid {cls} fragment: {line!r}")
        mz, intensity, name, role = match.groups()
        fragments.append(FragmentRecord(float(mz), name.decode(), role.decode(), float(intensity)))
    edited = curate_gd1_linkage(cls, fragments)
    return (header + separator + f"{len(edited)}\n".encode("ascii")
            + encode_fragments(edited))


def expected(record):
    if record.compound_class in GD1_LINKAGE_HG and record.adduct == GD1_LINKAGE_ADDUCT:
        return replace(record, fragments=curate_gd1_linkage(record.compound_class, record.fragments))
    return record


def write_source(previous, destination, additions):
    classes = {cls.encode(): cls for cls in GD1_LINKAGE_HG}
    changed = Counter()
    residual = b""
    with gzip.open(previous, "rb") as source, destination.open("xb") as output:
        with gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=0, compresslevel=5) as revised:
            for chunk in iter(lambda: source.read(4 << 20), b""):
                blocks = (residual + chunk).split(b"\n\n")
                residual = blocks.pop()
                for block in blocks:
                    cls = classes.get(block.partition(b"CompoundClass: ")[2].partition(b"\n")[0])
                    if cls and block.partition(b"PrecursorType: ")[2].partition(b"\n")[0].decode() == GD1_LINKAGE_ADDUCT:
                        block = revise_linkage_block(block, cls)
                        changed[cls] += 1
                    revised.write(block + b"\n\n")
            if residual.strip():
                raise ValueError("Trailing incomplete MSP record")
            for addition in additions:
                revised.write(addition + b"\n\n")
            revised.write(residual)
    return changed


def build(source, previous_index, destination):
    destination.mkdir(parents=True, exist_ok=True)
    msp = destination / "sphingolipid_positive.msp.gz"
    additions, identities = reviewed_blocks()
    changed = write_source(source, msp, additions)
    print("Updated linkage records:", dict(changed), flush=True)
    result = rebuild_verified_index(msp, previous_index, destination / "sphingolipid_positive.sqlite",
                                    additional_identities=identities, revision=ENGINE_REVISION,
                                    expected_transform=expected)
    result["updated_msp_records_by_class"] = changed
    (destination / "positive.audit.json").write_text(json.dumps(result, indent=2) + "\n",
                                                        encoding="utf8", newline="\n")
    print("Verified positive index:", result["metadata"]["record_count"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "previous_index", "destination"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    build(args.source, args.previous_index, args.destination)
