"""Presentation labels and compatibility with historical fragment exports."""
import ast
from dataclasses import replace
import json
import re


# Positive GM3 has two hexosyl residues between Neu5Ac and ceramide.
_GM3_LOSSES = {
    'M+H-C11H17NO8': 'Y2 · −Neu5Ac',
    'M+H-C11H17NO8-H2O': 'Z2 · −Neu5Ac−H2O',
    'M+H-C11H17NO8-1Hex': 'Y1 · −Neu5Ac−Hex',
    'M+H-C11H17NO8-1Hex-H2O': 'Z1 · −Neu5Ac−Hex−H2O',
    'M+H-C11H17NO8-2Hex': 'Y0 · −Neu5Ac−2Hex',
    'M+H-C11H17NO8-2Hex-H2O': 'Z0 · −Neu5Ac−2Hex−H2O',
}
_GM3_INDEX_NAMES = {name: key for key, name in _GM3_LOSSES.items()}
_RESIDUE = re.compile(r'(?<=-)C11H17NO8(?=-|$)')


def fragment_name(name, compound_class, adduct):
    if not isinstance(name, str) or ('Aux ' not in name and 'C11H17NO8' not in name):
        return name
    if ' | ' in name:
        return ' | '.join(fragment_name(part, compound_class, adduct) for part in name.split(' | '))
    name = name.removeprefix('Aux ')
    if str(compound_class) == 'GM3' and str(adduct) == '[M+H]+' and name in _GM3_LOSSES:
        return _GM3_LOSSES[name]
    return _RESIDUE.sub('Neu5Ac', name)


def named_library_record(record):
    """Build an independent presentation copy at an explicit output boundary."""
    return replace(record, fragments=[
        replace(f, name=fragment_name(f.name, record.compound_class, record.adduct))
        for f in record.fragments
    ])


def indexed_rule_record(record):
    """Recover legacy display-only exports using the persisted ion roles.

    This is an import adapter. Internal candidates always carry rule identifiers,
    including when the caller copies the fragments into a plain Python list.
    """
    from ._vendor.lipidgate.ms2.headgroup_core import GANGLIOSIDES, GM3_PROTONATED_BACKBONE

    cls, adduct = record.compound_class, record.adduct
    if not adduct.endswith('+') or cls not in GANGLIOSIDES | {'GM2', 'GM3', 'GD2', 'GD1b', 'Gb4'}:
        return record
    if any(f.name.startswith('Aux ') for f in record.fragments):
        return record

    restored = []
    for f in record.fragments:
        name = f.name
        if cls == 'GM3':
            if adduct == '[M+H]+' and name in _GM3_INDEX_NAMES:
                name = _GM3_INDEX_NAMES[name]
                if name not in GM3_PROTONATED_BACKBONE:
                    name = 'Aux ' + name
            elif adduct == '[M+2H]2+' and name.startswith('M+H-Neu5Ac-'):
                name = name.replace('M+H-Neu5Ac-', 'M+H-C11H17NO8-', 1)
            elif f.fragment_type == 'Common' and name.startswith('[Neu5Ac+'):
                name = 'Aux ' + name
        elif f.fragment_type == 'Common' and (
            (cls == 'GD1b' and name == 'Reference-HG-366.1400')
            or (cls == 'Gb4' and name == 'M+H-HexNAc-3Hex-2H2O')
            or (cls in GANGLIOSIDES | {'GM2', 'GD2'} and name.startswith(('B', 'Y', 'Z'))
                and name != 'Z0-H2O')
        ):
            name = 'Aux ' + name
        restored.append(f if name == f.name else replace(f, name=name))
    return record if restored == record.fragments else replace(record, fragments=restored)


def matched_fragment_text(value, compound_class, adduct):
    if not isinstance(value, str) or ('Aux ' not in value and 'C11H17NO8' not in value):
        return value
    parts = []
    for entry in value.split('; '):
        mass, space, name = entry.partition(' ')
        if space and re.fullmatch(r'\d+(?:\.\d+)?', mass):
            parts.append(mass + space + fragment_name(name, compound_class, adduct))
        else:
            parts.append(fragment_name(entry, compound_class, adduct))
    return '; '.join(parts)


def canonical_evidence(value, compound_class, adduct):
    if not isinstance(value, str) or ('Aux ' not in value and 'C11H17NO8' not in value):
        return value
    try:
        evidence = json.loads(value)
    except ValueError:
        return value
    if not isinstance(evidence, dict) or not isinstance(evidence.get('fragments'), list):
        return value
    changed = False
    for ion in evidence['fragments']:
        if isinstance(ion, dict) and 'name' in ion:
            name = fragment_name(ion['name'], compound_class, adduct)
            if name != ion['name']:
                ion['name'] = name
                changed = True
    if not changed:
        return value
    return json.dumps(evidence, ensure_ascii=False, separators=(',', ':'))


def fragment_list(value, compound_class, adduct):
    if isinstance(value, str):
        if 'Aux ' not in value and 'C11H17NO8' not in value:
            return value
        try:
            items = ast.literal_eval(value)
        except (ValueError, SyntaxError):
            return fragment_name(value, compound_class, adduct)
        if isinstance(items, (list, tuple)):
            return repr(fragment_list(items, compound_class, adduct))
    elif isinstance(value, (list, tuple)):
        return type(value)(fragment_name(v, compound_class, adduct) for v in value)
    return value


FRAGMENT_COLUMNS = {'matched_fragments': matched_fragment_text, 'ms2_evidence_json': canonical_evidence,
                    '碎片': fragment_list}
