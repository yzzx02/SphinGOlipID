"""Build a positive MSP and matching searchable index from the checked r10 pair."""
import argparse
from collections import Counter
from contextlib import closing
from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
import re

from sphingolipid_toolkit.backbone_support import BACKBONE_ION, supports_backbone_ion
from sphingolipid_toolkit._vendor.lipidgate.ms2.indexed_library import IndexedLibrary, write_streaming_library_index
from sphingolipid_toolkit._vendor.lipidgate.ms2.provenance import sha256 as digest

REVISION = 'positive-backbone-support-60'
BASE_INDEX = '9e2ca71ece337e6d61fb0298205cc686cb7b90b1c51656b88c8584a58154321b'
BASE_MSP = '3f3271c70e8e7a1e85dd0048d31a91fc238b2cbab5960ffa6e82b5842378854b'
PEAK = b'60.044390 100.00 "[C2H5NO+H]+" "Common"'
COUNT = re.compile(rb'(?m)^Num Peaks: (\d+)\r?$')


def revise_block(block, counts):
    if b'PrecursorType: [M+H]+\n' not in block:
        return block
    cls = block.partition(b'CompoundClass: ')[2].partition(b'\n')[0].decode()
    name = block.partition(b'Name: ')[2].partition(b'\n')[0].decode()
    if not supports_backbone_ion(cls, name, '[M+H]+'):
        return block
    head = COUNT.search(block)
    if head is None:
        raise ValueError(f'Missing peak count: {name}')
    peaks = block[head.end():].strip().splitlines()
    if len(peaks) != int(head[1]) or any(abs(float(p.split()[0])-BACKBONE_ION.mz)<.0001 for p in peaks):
        raise ValueError(f'Unexpected peak list or duplicate at 60.0444: {name}')
    counts[cls] += 1
    return block[:head.start(1)] + str(len(peaks)+1).encode() + block[head.end(1):].rstrip(b'\n') + b'\n' + PEAK


def build(previous, directory):
    directory.mkdir(parents=True, exist_ok=True)
    filename = 'sphingolipid_positive'
    raw, index = (previous / (filename + ext) for ext in ('.msp.gz', '.sqlite'))
    revised, rebuilt = directory / raw.name, directory / index.name
    if digest(raw) != BASE_MSP or digest(index) != BASE_INDEX or revised.exists() or rebuilt.exists():
        raise ValueError('Expected the checked r10 input and an unused output directory')
    raw_counts, indexed_counts = Counter(), Counter()
    content = hashlib.sha256()
    with gzip.open(raw, 'rb') as source, revised.open('xb') as target, gzip.GzipFile(
            filename='', fileobj=target, mode='wb', compresslevel=5, mtime=0) as writer:
        tail = b''
        for chunk in iter(lambda: source.read(4 << 20), b''):
            blocks = (tail + chunk).split(b'\n\n')
            tail = blocks.pop()
            data = b''.join(revise_block(block, raw_counts) + b'\n\n' for block in blocks)
            writer.write(data)
            content.update(data)
        if tail.strip():
            raise ValueError('Incomplete MSP block')
        writer.write(tail)
        content.update(tail)
    print('Revised MSP records:', sum(raw_counts.values()), flush=True)

    def transformed(record):
        if not supports_backbone_ion(record.compound_class, record.lipid_chain_name, record.adduct):
            return record
        if any(abs(f.mz-BACKBONE_ION.mz)<.0001 for f in record.fragments):
            raise ValueError(f'Duplicate at 60.0444 in record {record.record_id}')
        return replace(record, fragments=[*record.fragments, BACKBONE_ION])

    def records(original):
        for record in original:
            updated = transformed(record)
            if updated is not record:
                indexed_counts[record.compound_class] += 1
            yield updated

    with closing(IndexedLibrary(index)) as original:
        identity = {key:original.metadata[key] for key in ('version','rules_sha256')}
        identity.update(source_sha256=digest(revised), revision=REVISION, previous_index_sha256=BASE_INDEX)
        metadata = write_streaming_library_index(rebuilt, records(original), identity)
    with closing(IndexedLibrary(index)) as original, closing(IndexedLibrary(rebuilt)) as updated:
        if len(original) != 753576 or len(updated) != len(original):
            raise ValueError('Positive record count changed')
        for old, new in zip(original, updated, strict=True):
            if transformed(old) != new:
                raise ValueError(f'Unexpected record change: {old.record_id}')
    if not raw_counts or raw_counts.keys() != indexed_counts.keys():
        raise ValueError(f'MSP/index coverage differs: {raw_counts.keys() ^ indexed_counts.keys()}')
    manifest = json.loads((previous.parent/'library_revision.json').read_text(encoding='utf8'))
    manifest['positive'].update(metadata=metadata, source_bytes=revised.stat().st_size,
        index_bytes=rebuilt.stat().st_size, index_sha256=digest(rebuilt), raw_content_sha256=content.hexdigest(),
        revision=REVISION, optional_backbone_ion={'mz':BACKBONE_ION.mz,'name':BACKBONE_ION.name,
        'msp_records':dict(sorted(raw_counts.items())), 'indexed_records':dict(sorted(indexed_counts.items()))})
    (directory/'library_revision.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf8',newline='\n')
    print('Verified positive records:', len(original), 'with optional product:', sum(indexed_counts.values()),flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('previous',type=Path)
    parser.add_argument('destination',type=Path)
    args=parser.parse_args()
    build(args.previous,args.destination)
