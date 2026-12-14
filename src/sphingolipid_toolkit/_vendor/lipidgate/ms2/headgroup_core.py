"""Positive glycosphingolipid headgroup channels, by precursor and product charge."""
from dataclasses import replace
from functools import lru_cache

from .library_fragment_policy import WATER_MONOISOTOPIC_MASS
from .models import FragmentRecord
from .positive_ganglioside import PROTON, RESIDUE_MASSES
from .positive_gm3 import B1_NAME

GM2_B = frozenset({'B1alpha', 'B1alpha-H2O', 'B2Y2alpha', 'B2', 'B3'})
GM2_CORE = GM2_B | {'Y0', 'Z0', 'Y2beta'}
GM2_PROTONATED_CORE = frozenset({'Y0', 'Z0', 'Y2beta', 'B1alpha', 'B2', 'B3'})
GM3_PROTONATED_BACKBONE = frozenset({
    'M+H-C11H17NO8-2Hex-H2O',  # Z0
    'M+H-C11H17NO8-1Hex-H2O',  # Z1
})
GM3_PROTONATED_CORE = GM3_PROTONATED_BACKBONE | {B1_NAME, '[Neu5Ac+H-2H2O]+'}
GD2_DOUBLE_CORE = frozenset({'Y0', 'Z0', 'Y1', 'Y2beta', 'Z2beta', 'B1alpha'})
GD2_PROTONATED_CORE = GD2_DOUBLE_CORE | {'B3', 'B4'}
MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS = frozenset({
    ('GD1-OAc', '[M+2H]2+'), ('GD1-OAc', '[M+H+NH4]2+'),
    ('GT1-OAc', '[M+2H]2+'), ('GQ1', '[M+2H]2+'),
})
MODIFIED_TOTAL_GANGLIOSIDES = frozenset(cls for cls, _ in MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS)
TOTAL_ONLY_ACIDIC_ADDUCTS = MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS | {
    ('GD2', '[M+2H]2+'), ('SHexCer', '[M+H-H2O]+'),
}
OAC_NEUAC_PRODUCTS = frozenset({'B-NeuAcOAc', 'B-NeuAcOAc-H2O', 'B-NeuAc2OAc-H2O'})
EXTENDED_HEXNAC_PRODUCTS = frozenset({'B-HexHexNAc', 'B-HexHexNAcNeuAc'})
GANGLIOSIDES = frozenset({'GM1', 'GD1', 'GD3', 'GT1', 'Gal-Fuc-GM1', 'Gal-Fuc-GD1'})
CURATED = GANGLIOSIDES | {'GD2', 'GM2', 'GM3', 'Gb4'}
REVISION = 'sphingolipid-gm3-half-hg-20261209-r10'

_HEX, _HEXNAC, _NEUAC, _ = RESIDUE_MASSES
_GD1A_GLYCAN = _HEX + _HEXNAC + _NEUAC + PROTON
_GD1B_GLYCAN = 2 * _NEUAC + PROTON
GD1_LINKAGE_ADDUCT = '[M+2NH4]2+'
GD1_LINKAGE_HG = {
    'GD1a': {'B-HexHexNAcNeuAc': _GD1A_GLYCAN,
             'B-HexHexNAcNeuAc-H2O': _GD1A_GLYCAN - WATER_MONOISOTOPIC_MASS},
    'GD1b': {'B-NeuAc2': _GD1B_GLYCAN,
             'B-NeuAc2-H2O': _GD1B_GLYCAN - WATER_MONOISOTOPIC_MASS},
}

_ANCHORS = frozenset({'Y0', 'Z0', 'B-NeuAc', 'B-NeuAc-H2O'})
_EXTENDED = frozenset({'B-HexHexNAc', 'B[Hex1;HexNAc1;NeuAc1]'})
_REFERENCE_ALIASES = {
    'B-HexHexNAc': 'Reference-HG-366.1400',
    'B[Hex1;HexNAc1;NeuAc1]': 'Reference-HG-657.2354',
}
_BACKBONES = {
    'GM1': frozenset({'Z1', 'Z[Hex2]'}),
    'GD1': frozenset({'Y1', 'Z1'}),
    'GT1': frozenset({'Y1', 'Z1'}),
}


@lru_cache(maxsize=64)
def ganglioside_headgroup_core(cls, double_charge, names):
    """Select fixed diagnostic channels using class-specific observed support."""
    if cls.startswith('Gal-Fuc'):
        n = 1 if cls == 'Gal-Fuc-GM1' else 2
        selected = {'B-HexHexNAc', 'B[Hex1;HexNAc1;Fuc1]',
                    f'Y[Hex3;HexNAc1;NeuAc{n}]', f'Z[Hex3;HexNAc1;NeuAc{n}]'}
    elif cls == 'GD3':
        selected = {'Z[Hex2]', 'B[Hex1;NeuAc1]'}
        selected.add('Z[Hex2;NeuAc1]' if double_charge else 'Z1')
    else:
        selected = _BACKBONES[cls] | _EXTENDED
    core = frozenset(_REFERENCE_ALIASES.get(name, name) if name not in names else name for name in selected)
    return core | _ANCHORS


def curate_gd1_linkage(cls, fragments):
    markers = GD1_LINKAGE_HG[cls]
    backbone = []
    observed = {}
    for fragment in fragments:
        name = fragment.name
        if name in markers or (cls == 'GD1a' and name == 'Reference-HG-657.2354'):
            observed[('B-HexHexNAcNeuAc' if name.startswith('Reference-HG-') else name)] = fragment
            continue
        if name == 'Reference-HG-366.1400':
            fragment = replace(fragment, name='Aux Reference-HG-366.1400',
                               fragment_type='Common', required_group=None)
        elif name in {'LCB-H2O', 'LCB-2H2O'} and fragment.fragment_type != 'LCB碎片':
            fragment = replace(fragment, fragment_type='LCB碎片', required_group=None)
        backbone.append(fragment)
    for name, mz in markers.items():
        if name in observed:
            fragment = replace(observed[name], name=name, mz=round(mz, 6),
                               fragment_type='Diagnostic_HG', required_group=None)
        else:
            fragment = FragmentRecord(round(mz, 6), name, 'Diagnostic_HG')
        backbone.append(fragment)
    return sorted(backbone, key=lambda fragment: fragment.mz)


def curate_headgroup(cls, adduct, fragments):
    if cls in GD1_LINKAGE_HG and adduct == GD1_LINKAGE_ADDUCT:
        return curate_gd1_linkage(cls, fragments)
    if cls not in CURATED or not adduct.endswith('+'):
        return fragments
    result = []
    seen = set()
    gm2_core = GM2_PROTONATED_CORE if adduct == '[M+H]+' else GM2_CORE
    gd2_core = GD2_DOUBLE_CORE | {'Z1'} if adduct == '[M+2H]2+' else GD2_PROTONATED_CORE
    extended_core = (
        ganglioside_headgroup_core(cls, adduct.endswith('2+'), frozenset(f.name for f in fragments))
        if cls in GANGLIOSIDES else frozenset()
    )
    for f in fragments:
        name = f.name.removeprefix('Aux ')
        if cls == 'GM2':
            auxiliary = (f.fragment_type in {'Diagnostic_HG','Diagnostic_B'} or name.startswith(('Y','Z','B'))) and name not in gm2_core
        elif cls == 'GM3' and adduct == '[M+H]+':
            auxiliary = f.fragment_type in {'Diagnostic_HG', 'Diagnostic_B'} and name not in GM3_PROTONATED_CORE
            if name in GM3_PROTONATED_CORE:
                role = 'Diagnostic_HG' if name in GM3_PROTONATED_BACKBONE else 'Diagnostic_B'
                if (f.name, f.fragment_type) != (name, role):
                    f = replace(f, name=name, fragment_type=role, required_group=None)
        elif cls == 'GD2' and adduct in {'[M+H]+', '[M+2H]2+'}:
            auxiliary = name.startswith(('Y', 'Z', 'B')) and name not in gd2_core
            if name in gd2_core:
                role = 'Diagnostic_B' if name.startswith('B') else 'Diagnostic_HG'
                if (f.name, f.fragment_type) != (name, role):
                    f = replace(f, name=name, fragment_type=role, required_group=None)
        elif cls in GANGLIOSIDES:
            diagnostic = f.fragment_type in {'Diagnostic_HG', 'Diagnostic_B'}
            auxiliary = diagnostic and name not in extended_core
            if diagnostic and name in _REFERENCE_ALIASES.values() and not auxiliary:
                f = replace(f, fragment_type='Diagnostic_B')
        elif cls == 'Gb4':
            auxiliary = name == 'M+H-HexNAc-3Hex-2H2O'
        else:
            auxiliary = name in {'[Neu5Ac+Hex+H-H2O]+','[Neu5Ac+2Hex+H-H2O]+'}
        if auxiliary:
            f = replace(f, name='Aux '+name, fragment_type='Common', required_group=None)
        elif cls=='GM2' and name in GM2_B and f.fragment_type!='Diagnostic_B':
            f = replace(f, fragment_type='Diagnostic_B')
        # Imported older family MSPs can contain a regenerated counterpart.
        key = (f.name,round(f.mz,4))
        if key not in seen:
            result.append(f)
            seen.add(key)
    if cls=='GM2' and not any(f.name.removeprefix('Aux ')=='B1alpha-H2O' for f in result):
        b1=next((f for f in result if f.name=='B1alpha'),None)
        if b1:
            role = 'Diagnostic_B' if 'B1alpha-H2O' in gm2_core else 'Common'
            name = 'B1alpha-H2O' if role == 'Diagnostic_B' else 'Aux B1alpha-H2O'
            result.append(replace(b1, name=name, fragment_type=role,
                                  mz=round(b1.mz-WATER_MONOISOTOPIC_MASS,4)))
    return sorted(result,key=lambda f:f.mz)
