"""Refresh the packaged indexes for the four-channel protonated GM3 rule."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path

from build_acidic_hg8_library import revise_block
from extend_verified_modified_sphingoid_library import rebuild_verified_index
from sphingolipid_toolkit.engine import ENGINE_REVISION
from sphingolipid_toolkit._vendor.lipidgate.ms2.headgroup_core import curate_headgroup


def is_protonated_gm3(block):
    compound_class = block.partition(b"CompoundClass: ")[2].partition(b"\n")[0]
    adduct = block.partition(b"PrecursorType: ")[2].partition(b"\n")[0]
    return compound_class == b"GM3" and adduct == b"[M+H]+"


def revise_source(source, destination):
    changed = 0
    residual = b""
    with gzip.open(source, "rb") as incoming, destination.open("xb") as file:
        with gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0, compresslevel=5) as outgoing:
            for chunk in iter(lambda: incoming.read(4 << 20), b""):
                blocks = (residual + chunk).split(b"\n\n")
                residual = blocks.pop()
                for block in blocks:
                    if is_protonated_gm3(block):
                        revised = revise_block(block, "GM3")
                        changed += revised != block
                        block = revised
                    outgoing.write(block + b"\n\n")
            if residual.strip():
                raise ValueError("Unexpected MSP content after the final record")
            outgoing.write(residual)
    if not changed:
        raise ValueError("No protonated GM3 records were updated")
    return changed


def expected(record):
    if (record.compound_class, record.adduct) == ("GM3", "[M+H]+"):
        return replace(record, fragments=curate_headgroup("GM3", "[M+H]+", record.fragments))
    return record


def build(previous, destination, polarity):
    destination.mkdir(parents=True, exist_ok=True)
    source = previous / f"sphingolipid_{polarity}.msp.gz"
    revised = destination / source.name
    updated = 0
    if polarity == "positive":
        updated = revise_source(source, revised)
        source = revised
    print("Updated MSP records:", updated, flush=True)
    filename = f"sphingolipid_{polarity}.sqlite"
    result = rebuild_verified_index(
        source, previous / filename, destination / filename, revision=ENGINE_REVISION,
        expected_transform=expected if polarity == "positive" else None,
    )
    result["updated_protonated_gm3_records"] = updated
    (destination / f"{polarity}.audit.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf8", newline="\n",
    )
    print("Verified index:", polarity, result["metadata"]["record_count"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("polarity", choices=("positive", "negative"))
    options = parser.parse_args()
    build(options.previous, options.destination, options.polarity)
