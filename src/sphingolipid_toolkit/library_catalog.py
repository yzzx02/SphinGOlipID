"""Identification-library names and the historical MS1 reference catalog."""
from collections.abc import Sequence
import csv
from collections import Counter
from dataclasses import replace
from functools import lru_cache
import gzip
from importlib.resources import files
import json
import math
import re

from .fragment_nomenclature import FRAGMENT_COLUMNS, indexed_rule_record


_LACCER = re.compile(r'(?<![\w])LacCer(?![\w])', re.IGNORECASE)
_HYDROXY_SUFFIX = re.compile(r'(\([mdt]\d+:\d+(?:/(?:\d+:\d+|x:y))?)\)\(([dt])OH\)')
LIPID_NAME_COLUMNS = frozenset({
    'compound_class', 'canonical_class', 'lipid_class', 'classy', 'matched_name', 'lipid_name',
    'lipid_chain_name', 'library_species_name', 'reference_name', 'reference_class_aliases',
    'annotation', 'name', 'Lipid', '注释', '母离子', 'ecn_family', 'matched_fragments',
    'Annotation', 'Fragment Assignments', 'Homologous Series',
})


def _library_alias(name):
    if not isinstance(name, str) or 'laccer' not in name.lower():
        return name
    return _LACCER.sub('Hex2Cer', name)


def reported_library_name(name):
    """Move legacy hydroxyl suffixes inside the reported composition."""
    name = _library_alias(name)
    if not isinstance(name, str) or 'OH)' not in name:
        return name
    return _HYDROXY_SUFFIX.sub(lambda m: m[1] + (';O2)' if m[2] == 'd' else ';O3)'), name)


def reported_parameter(key, value):
    if not isinstance(value, str) or 'laccer' not in value.lower():
        return value
    if key == 'acidic_weights':
        return reported_library_name(value)
    if key != 'library_revision_json':
        return value
    manifest = json.loads(value)
    for mode in ('positive', 'negative'):
        section = manifest.get(mode, {})
        metadata = section.get('metadata', {})
        if 'classes' in metadata:
            metadata['reported_classes'] = list(dict.fromkeys(map(reported_library_name, metadata.pop('classes'))))
        if 'raw_class_counts' in section:
            counts = Counter()
            for name, count in section.pop('raw_class_counts').items():
                counts[reported_library_name(name)] += count
            section['reported_class_counts'] = dict(counts)
    return json.dumps(manifest, ensure_ascii=False, separators=(',', ':'), sort_keys=True)


def normalize_result_names(frame):
    """Normalize lipid columns without touching file names, scan IDs or evidence hashes."""
    for column in LIPID_NAME_COLUMNS.intersection(frame.columns):
        frame[column] = frame[column].map(reported_library_name, na_action='ignore')
    if FRAGMENT_COLUMNS.keys() & set(frame.columns):
        classes = frame.get('compound_class')
        if classes is None and 'lipid_name' in frame:
            classes = frame['lipid_name'].map(lambda v: v.partition('(')[0] if isinstance(v, str) else '')
        if classes is None:
            classes = [''] * len(frame)
        adducts = frame.get('adduct', [''] * len(frame))
        for col in FRAGMENT_COLUMNS.keys() & set(frame.columns):
            fn = FRAGMENT_COLUMNS[col]
            frame[col] = [fn(value, cls, adduct) for value, cls, adduct in zip(frame[col], classes, adducts)]
    if {'parameter', 'value'} <= set(frame.columns):
        for index, key in frame['parameter'].items():
            frame.at[index, 'value'] = reported_parameter(key, frame.at[index, 'value'])
    return frame


class IdentificationLibrary(Sequence):
    """Read records under their reported names while sharing the original index."""

    def __init__(self, records, classes):
        self.records = records
        self.available_classes = tuple(sorted({reported_library_name(c) for c in classes}))

    def _named(self, record):
        names = (record.compound_class, record.lipid_name, record.lipid_chain_name)
        cls, species, chain = map(_library_alias, names)
        if names != (cls, species, chain):
            record = replace(record, compound_class=cls, lipid_name=species, lipid_chain_name=chain)
        return indexed_rule_record(record)

    def __len__(self):
        return len(self.records)

    def __getitem__(self, index):
        records = self.records[index]
        if isinstance(index, slice):
            return [self._named(record) for record in records]
        return self._named(records)

    def close(self):
        close = getattr(self.records, 'close', None)
        if close is not None:
            close()


def iter_reference_names():
    source=files('sphingolipid_toolkit').joinpath('data','reference_names.csv.gz')
    with source.open('rb') as binary,gzip.open(binary,'rt',encoding='utf-8',newline='') as handle:
        for row in csv.DictReader(handle):
            row['canonical_class'] = reported_library_name(row['canonical_class'])
            row['reference_name'] = reported_library_name(row['reference_name'])
            yield row


def reference_name_candidates(precursor_mz,ppm=10.,*,include_reference_only=False):
    """Return MS1-only candidates with explicit MS2-coverage status.

    This function never admits, confirms chains or ranks an MS2 identification.
    """
    if not math.isfinite(precursor_mz) or precursor_mz<=0 or not math.isfinite(ppm) or ppm<=0:
        raise ValueError('Precursor m/z and ppm must be positive and finite')
    result=[]
    for row in iter_reference_names():
        if not row['precursor_mz']:continue
        if not include_reference_only and row['coverage_status']!='ms2_composition_covered':continue
        value=float(row['precursor_mz'])
        error=(precursor_mz-value)/value*1e6
        if abs(error)<=ppm:
            result.append(dict(row,precursor_error_ppm=error,evidence_level='MS1 reference candidate'))
    return result


@lru_cache(maxsize=1)
def _aliases():
    path=files('sphingolipid_toolkit').joinpath('data','name_aliases.json')
    try:return json.loads(path.read_text(encoding='utf-8'))
    except FileNotFoundError:return {}


def reference_aliases_for_class(compound_class):
    if compound_class in {'Hex2Cer', 'LacCer'}:
        names = (*_aliases().get('Hex2Cer', ()), *_aliases().get('LacCer', ()))
        return tuple(dict.fromkeys(reported_library_name(name) for name in names))
    return tuple(_aliases().get(compound_class,()))
