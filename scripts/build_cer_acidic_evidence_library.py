"""Append verified total compositions and freshly normalize their positive index."""

import argparse
import gzip
import json
from pathlib import Path
import re
from shutil import copyfileobj

from build_acidic_gsl_library import formula_mass
from extend_verified_modified_sphingoid_library import rebuild_verified_index
from sphingolipid_toolkit.engine import ENGINE_REVISION
from sphingolipid_toolkit._vendor.lipidgate.ms2.headgroup_core import (
    EXTENDED_HEXNAC_PRODUCTS, GD2_DOUBLE_CORE, MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS, OAC_NEUAC_PRODUCTS,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_dehydrated_ceramide import (
    ADDUCT as CER_ADDUCT, BACKBONE_LOSS, BACKBONE_TYPE, REQUIRED_LCB, REQUIRED_PRODUCTS,
)
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_ganglioside import ADDUCTS, NH3, PROTON, RESIDUE_MASSES, WATER
from sphingolipid_toolkit._vendor.lipidgate.ms2.positive_gd2 import GLYCAN, YZ_LOSSES
from sphingolipid_toolkit._vendor.lipidgate.ms2.provenance import sha256

EVIDENCE = Path(__file__).resolve().parents[1] / 'config/positive_cer_acidic_evidence_20261209.json'
HEX, HEXNAC, NEUAC, _ = RESIDUE_MASSES
FORMALDEHYDE = formula_mass('CH2O')
ACETYL = formula_mass('C2H2O')


def ceramide_products(entry, neutral):
    base = entry['source_lcb']
    if base['series'] != 'd':
        raise ValueError('Reviewed Cer references require a dihydroxy base')
    carbon, db = base['carbon'], base['double_bonds']
    sphingoid = formula_mass(f'C{carbon}H{2 * carbon + 3 - 2 * db}NO2') + PROTON
    dehyd = neutral + PROTON - WATER
    ions = {
        'LCB-H2O': (sphingoid - WATER, 'LCB碎片'),
        'LCB-2H2O': (sphingoid - 2 * WATER, 'LCB碎片'),
        BACKBONE_LOSS: (dehyd - 2 * WATER, BACKBONE_TYPE),
        'LCB-CH2O-H2O': (sphingoid - WATER - FORMALDEHYDE, 'Common'),
        'M+H-2H2O': (dehyd - WATER, 'Common'),
        'M+H-CH2O-2H2O': (dehyd - WATER - FORMALDEHYDE, 'Common'),
    }
    return ions, tuple({name} for name in sorted(REQUIRED_PRODUCTS))


def gd2_products(neutral):
    y0 = neutral + PROTON - GLYCAN
    masses = {name: neutral + PROTON - loss for name, loss in YZ_LOSSES.items()}
    masses.update({'Y0': y0, 'Z1': y0 + HEX - WATER, 'B1alpha': NEUAC + PROTON})
    channels = (GD2_DOUBLE_CORE - {'Y2beta'}) | {'Z1'}
    ions = {name: (masses[name], 'Diagnostic_B' if name == 'B1alpha' else 'Diagnostic_HG')
            for name in channels}
    return ions, ({'Y0', 'Z0'}, {'Y1', 'Z1', 'Z2beta'}, {'B1alpha'})


def total_ganglioside_products(cls, neutral):
    count = {'GD1-OAc': 2, 'GT1-OAc': 3, 'GQ1': 4}[cls]
    glycan = 3 * HEX + HEXNAC + count * NEUAC + (0 if cls == 'GQ1' else ACETYL)
    y0 = neutral + PROTON - glycan
    masses = {'Y0': y0, 'Z0': y0 - WATER, 'B-NeuAc': NEUAC + PROTON,
              'B-HexHexNAcNeuAc': HEX + HEXNAC + NEUAC + PROTON}
    if cls == 'GQ1':
        masses.update({'Z-Cer+Hex2': y0 + 2 * HEX - WATER, 'B-HexNeuAc': HEX + NEUAC + PROTON})
        additional = ({'Z-Cer+Hex2'}, {'B-HexHexNAcNeuAc'})
    else:
        masses.update({
            'B-HexHexNAc': HEX + HEXNAC + PROTON,
            'B-NeuAcOAc': NEUAC + ACETYL + PROTON,
            'B-NeuAcOAc-H2O': NEUAC + ACETYL + PROTON - WATER,
            'B-NeuAc2OAc-H2O': 2 * NEUAC + ACETYL + PROTON - WATER,
        })
        additional = (EXTENDED_HEXNAC_PRODUCTS, OAC_NEUAC_PRODUCTS)
    ions = {name: (mass, 'Diagnostic_HG') for name, mass in masses.items()}
    return ions, ({'Y0', 'Z0'}, {'B-NeuAc'}, *additional)


def block(entry, revision, precursor_tolerance, fragment_tolerance):
    cls, name, adduct = (entry[key] for key in ('class', 'name', 'adduct'))
    if not re.fullmatch(rf'{re.escape(cls)}\([dt]\d+:\d+\)', name):
        raise ValueError(f'Expected a total composition: {name}')
    neutral = formula_mass(entry['formula'])
    charge, ammonium, waters = ADDUCTS[adduct]
    precursor = (neutral + charge * PROTON + ammonium * NH3 - waters * WATER) / charge
    if cls == 'Cer' and adduct == CER_ADDUCT:
        ions, required = ceramide_products(entry, neutral)
    elif cls == 'GD2' and adduct == '[M+2H]2+':
        ions, required = gd2_products(neutral)
    elif (cls, adduct) in MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS:
        ions, required = total_ganglioside_products(cls, neutral)
    else:
        raise ValueError(f'Unreviewed class and adduct: {cls} {adduct}')
    spectra = entry['supporting_spectra']
    if not spectra or len({s['scan'] for s in spectra}) != len(spectra):
        raise ValueError(f'Distinct qualifying source scans are required for {name}')
    for spectrum in spectra:
        if spectrum['charge'] != charge or abs(spectrum['precursor_mz'] - precursor) > precursor_tolerance:
            raise ValueError(f'Precursor evidence differs for {name} at {spectrum["scan"]}')
        observed = {}
        for product in spectrum['products']:
            label = product['name']
            cutoff = .01 if cls == 'Cer' and label in REQUIRED_LCB else .005
            if (abs(product['mz'] - ions[label][0]) > fragment_tolerance
                    or product['relative_intensity'] < cutoff):
                raise ValueError(f'Product evidence differs for {name} at {spectrum["scan"]}')
            observed[label] = product['mz']
        if len(set(observed.values())) != len(observed) or any(not (group & observed.keys()) for group in required):
            raise ValueError(f'Missing independent diagnostic products for {name} at {spectrum["scan"]}')
    sources = ', '.join(s['scan'] for s in spectra)
    lines = [f'Name: {name}', f'PrecursorMZ: {precursor:.8f}', f'PrecursorType: {adduct}',
             f'CompoundClass: {cls}', f'Formula: {entry["formula"]}', f'Comment: MS1_name={name};polarity=+',
             f'LibraryRevision: {revision}', f'Source: {entry["dataset"]} {sources}',
             'SpectrumOrigin: theoretical total composition with measured diagnostic support',
             f'Num Peaks: {len(ions) + 1}']
    products = [(mass, label, role) for label, (mass, role) in ions.items()]
    products.append((precursor, adduct, 'Precursor Ion'))
    lines.extend(f'{mass:.6f} 100.00 "{label}" "{role}"' for mass, label, role in sorted(products))
    return ('\n'.join(lines) + '\n\n').encode('utf8')


def build(source, previous_index, destination):
    evidence = json.loads(EVIDENCE.read_bytes())
    if evidence['revision'] != ENGINE_REVISION:
        raise ValueError('The reviewed entries must match the engine revision')
    entries = evidence['entries']
    identities = {(e['class'], e['name'], e['formula'], e['adduct']) for e in entries}
    if len(entries) != len(identities):
        raise ValueError('Duplicate curated precursor')
    blocks = [block(e, ENGINE_REVISION, evidence['precursor_tolerance_da'], evidence['fragment_tolerance_da'])
              for e in entries]
    destination.mkdir(parents=True, exist_ok=True)
    msp = destination / 'sphingolipid_positive.msp.gz'
    with source.open('rb') as original, msp.open('xb') as target:
        copyfileobj(original, target, 4 << 20)
        with gzip.GzipFile(fileobj=target, filename='', mode='wb', mtime=0) as addition:
            addition.write(b'\n')
            addition.write(b''.join(blocks))
    audit = rebuild_verified_index(msp, previous_index, destination / 'sphingolipid_positive.sqlite',
                                   revision=ENGINE_REVISION, additional_identities=identities)
    audit['evidence_sha256'] = sha256(EVIDENCE)
    audit['added_total_compositions'] = [[e['name'], e['adduct']] for e in entries]
    (destination / 'positive.audit.json').write_text(json.dumps(audit, ensure_ascii=False, indent=2) + '\n',
                                                     encoding='utf8', newline='\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'previous_index', 'destination'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    build(args.source, args.previous_index, args.destination)
