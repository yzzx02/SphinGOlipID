"""Rebuild the acid HG-core library while preserving source record identities."""

import argparse
from collections import Counter
from dataclasses import replace
import gzip
from hashlib import sha256 as digest
import json
from pathlib import Path

from build_headgroup_library import PEAK
from extend_verified_modified_sphingoid_library import rebuild_verified_index
from sphingolipid_toolkit.engine import ENGINE_REVISION
from sphingolipid_toolkit._vendor.lipidgate.ms2.headgroup_core import GANGLIOSIDES, curate_headgroup
from sphingolipid_toolkit._vendor.lipidgate.ms2.models import FragmentRecord


def revise_block(block, compound_class):
    adduct = block.partition(b"PrecursorType: ")[2].partition(b"\n")[0].decode()
    header, marker, peaks = block.partition(b"Num Peaks: ")
    number, newline, peak_data = peaks.partition(b"\n")
    lines = peak_data.splitlines()
    if not marker or not newline or len(lines) != int(number):
        raise ValueError(f"Invalid MSP header or peak count for {compound_class}")
    parsed = []
    for line in lines:
        match = PEAK.fullmatch(line)
        if match is None:
            raise ValueError(f"Invalid MSP peak: {line!r}")
        parsed.append(match.groups())
    fragments = [FragmentRecord(float(mz), name.decode(), kind.decode()) for mz, _, name, kind in parsed]
    revised = {
        (fragment.name.removeprefix("Aux "), round(fragment.mz, 4)): fragment
        for fragment in curate_headgroup(compound_class, adduct, fragments)
    }
    output = []
    for line, tokens, fragment in zip(lines, parsed, fragments):
        mz, intensity, name, kind = tokens
        updated = revised[fragment.name.removeprefix("Aux "), round(fragment.mz, 4)]
        new_name, new_kind = updated.name.encode(), updated.fragment_type.encode()
        output.append(line if (name, kind) == (new_name, new_kind)
                      else b' '.join((mz, intensity, b'"' + new_name + b'"', b'"' + new_kind + b'"')))
    return header + marker + number + newline + b"\n".join(output)


def revise_source(source, destination):
    affected = {c.encode(): c for c in GANGLIOSIDES}
    changed = Counter()
    content = digest()
    residual = b""
    with gzip.open(source, "rb") as incoming, destination.open("xb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0, compresslevel=5) as outgoing:
            for chunk in iter(lambda: incoming.read(4 << 20), b""):
                blocks = (residual + chunk).split(b"\n\n")
                residual = blocks.pop()
                for block in blocks:
                    compound_class = affected.get(block.partition(b"CompoundClass: ")[2].partition(b"\n")[0])
                    if compound_class:
                        replacement = revise_block(block, compound_class)
                        changed[compound_class] += replacement != block
                        block = replacement
                    encoded = block + b"\n\n"
                    outgoing.write(encoded)
                    content.update(encoded)
            if residual.strip():
                raise ValueError("Unexpected MSP content after the last complete record")
            outgoing.write(residual)
            content.update(residual)
    return changed, content.hexdigest()


def expected(record):
    if record.compound_class not in GANGLIOSIDES or record.polarity != "+":
        return record
    return replace(record, fragments=curate_headgroup(record.compound_class, record.adduct, record.fragments))


def build(source, previous_index, directory, mode):
    directory.mkdir(parents=True, exist_ok=True)
    changed, source_digest = {}, None
    if mode == "positive":
        new_source = directory / "sphingolipid_positive.msp.gz"
        changed, source_digest = revise_source(source, new_source)
        source = new_source
        print("Revised MSP records", dict(changed), flush=True)
    indexed = directory / f"sphingolipid_{mode}.sqlite"
    result = rebuild_verified_index(source, previous_index, indexed, revision=ENGINE_REVISION,
                                    expected_transform=expected if mode == "positive" else None)
    result["updated_msp_records_by_class"] = changed
    if source_digest is not None:
        result["raw_content_sha256"] = source_digest
    (directory / f"{mode}.audit.json").write_text(json.dumps(result, indent=2) + "\n",
                                                  encoding="utf8", newline="\n")
    print("Verified", mode, result["metadata"]["record_count"], "records", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "previous_index", "destination"):
        parser.add_argument(name, type=Path)
    parser.add_argument("mode", choices=("positive", "negative"))
    args = parser.parse_args()
    build(args.source, args.previous_index, args.destination, args.mode)
