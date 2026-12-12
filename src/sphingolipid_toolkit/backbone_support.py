"""Optional C1–C2 backbone product in protonated sphingolipid spectra."""
import re

from ._vendor.lipidgate.ms2.models import FragmentRecord
from ._vendor.lipidgate.ms2.positive_catalog_glycosphingolipid import CLASSES as GLYCANS
from ._vendor.lipidgate.ms2.positive_ganglioside import CLASSES as GANGLIOSIDES


BACKBONE_ION = FragmentRecord(60.044390, '[C2H5NO+H]+', 'Common')
SUPPORTED_CLASSES = GLYCANS | GANGLIOSIDES | {
    'Cer', 'HexCer', 'Hex2Cer', 'LacCer', 'Hex3Cer', 'Cer1P', 'SM', 'LSM',
    'S1P', 'SPB', 'HexSPB', 'Hex3SPB', 'SHexSPB', 'SHexCer', 'SHexCer+O',
    'PE-Cer', 'PI-Cer', 'PG-Cer', 'CAEP', 'N-methylCAEP', 'Hex-IPC', 'MIP2C',
    'GM2', 'GM3', 'GD2', 'GQ1', 'GD1a', 'GD1b', 'GT1b', 'GQ1b', 'Gb4',
    'GD1-OAc', 'GT1-OAc', 'AHexCer',
}
_BASE = re.compile(r'[dt]\d+:\d+')


def supports_backbone_ion(compound_class, chain_name, adduct):
    if adduct != '[M+H]+' or compound_class not in SUPPORTED_CLASSES:
        return False
    # Both explicit chains and conventional d/t sum entries can report this
    # common ion. It does not establish an LCB length or hydroxyl position.
    backbone = chain_name.removeprefix(compound_class).lstrip(' (')
    return _BASE.match(backbone) is not None
