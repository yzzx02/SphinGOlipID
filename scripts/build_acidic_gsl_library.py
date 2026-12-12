"""Append reviewed acidic totals and freshly rebuild the positive index."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
from shutil import copyfileobj

from extend_verified_modified_sphingoid_library import rebuild_verified_index
from sphingolipid_toolkit._vendor.lipidgate.ms2.headgroup_core import GD2_DOUBLE_CORE
from sphingolipid_toolkit._vendor.lipidgate.ms2.library import normalize_imported_record
from sphingolipid_toolkit._vendor.lipidgate.ms2.library_fragment_policy import (
    CARBON_MONOISOTOPIC_MASS as C, HYDROGEN_MONOISOTOPIC_MASS as H,
    NITROGEN_MONOISOTOPIC_MASS as N, OXYGEN_MONOISOTOPIC_MASS as O,
    PROTON_MONOISOTOPIC_MASS as PROTON, WATER_MONOISOTOPIC_MASS as WATER,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_gd2 import B_IONS, GLYCAN, YZ_LOSSES
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_gm3 import HEX

EVIDENCE = Path(__file__).resolve().parents[1] / 'config/positive_acidic_gsl_evidence_20261208.json'
MASSES = {'C': C, 'H': H, 'N': N, 'O': O, 'S': 31.9720711744}
SULFURIC_ACID = 2 * H + MASSES['S'] + 4 * O


def formula_mass(formula):
    pairs = re.findall(r'([CHNOS])(\d*)', formula)
    if not pairs or ''.join(atom + count for atom, count in pairs) != formula:
        raise ValueError(f'Invalid acidic GSL formula: {formula}')
    return sum(MASSES[atom] * int(count or 1) for atom, count in pairs)


def products(entry):
    neutral = formula_mass(entry['formula'])
    adduct = entry['adduct']
    if (entry['class'], adduct) == ('GD2', '[M+2H]2+'):
        protonated = neutral + PROTON
        combined = {name: (protonated - loss, 'Diagnostic_HG') for name, loss in YZ_LOSSES.items()}
        combined['Y0'] = (protonated - GLYCAN, 'Diagnostic_HG')
        combined['B1alpha'] = (B_IONS['B1alpha'], 'Diagnostic_B')
        core = {name: combined[name] for name in GD2_DOUBLE_CORE}
        return (neutral + 2 * PROTON) / 2, 2, core, (
            {'Y0', 'Z0'}, {'Y1', 'Y2beta', 'Z2beta'}, {'B1alpha'},
        )
    if (entry['class'], adduct) == ('SHexCer', '[M+H-H2O]+'):
        precursor = neutral + PROTON - WATER
        core = {
            'M+H-H2O-H2SO4': (precursor - SULFURIC_ACID, 'Diagnostic_HG'),
            'M+H-H2O-H2SO4-C6H10O5': (precursor - SULFURIC_ACID - HEX, 'Diagnostic_HG'),
        }
        return precursor, 1, core, tuple({name} for name in core)
    raise ValueError(f'Unreviewed precursor family/adduct: {entry["class"]} {adduct}')


def block(entry, revision):
    precursor, charge, fragments, required = products(entry)
    name = entry['name']
    if not re.fullmatch(rf"{re.escape(entry['class'])}\([dt]\d+:\d+\)", name):
        raise ValueError(f'Expected a total composition: {name}')
    spectra = entry['supporting_spectra']
    if not spectra or len({s['scan'] for s in spectra}) != len(spectra):
        raise ValueError(f'Distinct qualifying source scans are required for {name}')
    for s in spectra:
        checked = {}
        if s['charge'] != charge or abs(s['precursor_mz'] / precursor - 1) > 1e-5:
            raise ValueError(f'Precursor evidence differs for {name} at {s["scan"]}')
        for hit in s['products']:
            mass = fragments[hit['name']][0]
            if abs(hit['mz'] / mass - 1) > 2e-5 or hit['relative_intensity'] < .005:
                raise ValueError(f'Product evidence differs for {name} at {s["scan"]}')
            checked[hit['name']] = hit['mz']
        if (len(set(checked.values())) != len(checked)
                or any(not (set(checked) & group) for group in required)):
            raise ValueError(f'Missing independent diagnostic evidence for {name} at {s["scan"]}')
    sources = ', '.join(s['scan'] for s in spectra)
    lines = [f'Name: {name}', f'PrecursorMZ: {precursor:.8f}', f'PrecursorType: {entry["adduct"]}',
             f'CompoundClass: {entry["class"]}', f'Formula: {entry["formula"]}',
             f'Comment: MS1_name={name};polarity=+', f'LibraryRevision: {revision}',
             f'Source: {entry["dataset"]} {sources}', 'SpectrumOrigin: theoretical total composition with measured diagnostic support',
             f'Num Peaks: {len(fragments) + 1}']
    all_products = [*[(mass, name, role) for name, (mass, role) in fragments.items()],
                    (precursor, entry['adduct'], 'Precursor Ion')]
    lines.extend(f'{mass:.6f} 100.00 "{label}" "{role}"' for mass, label, role in sorted(all_products))
    return '\n'.join(lines).encode('utf8') + b'\n\n'


def expected(record):
    key = record.compound_class, record.adduct
    if key in {('GM2', '[M+H]+'), ('GD2', '[M+H]+')}:
        return normalize_imported_record(record)
    return record


def build(source, previous_index, destination):
    document = json.loads(EVIDENCE.read_text(encoding='utf8'))
    revision = document['revision']
    destination.mkdir(parents=True, exist_ok=True)
    msp = destination / 'sphingolipid_positive.msp.gz'
    additions = {(e['class'], e['name'], e['formula'], e['adduct']) for e in document['entries']}
    if len(additions) != len(document['entries']):
        raise ValueError('Duplicate curated acidic precursor')
    with gzip.open(source, 'rb') as src, msp.open('xb') as target:
        with gzip.GzipFile(filename='', fileobj=target, mode='wb', mtime=0, compresslevel=5) as output:
            copyfileobj(src, output, 4 << 20)
            for entry in document['entries']:
                output.write(block(entry, revision))
    audit = rebuild_verified_index(msp, previous_index, destination / 'sphingolipid_positive.sqlite',
                                   revision=revision, additional_identities=additions, expected_transform=expected)
    audit['evidence_sha256'] = hashlib.sha256(EVIDENCE.read_bytes()).hexdigest()
    audit['added_total_compositions'] = [[e['name'], e['adduct']] for e in document['entries']]
    (destination / 'positive.audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2) + '\n',
                                                     encoding='utf8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'previous_index', 'destination'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    build(args.source, args.previous_index, args.destination)
