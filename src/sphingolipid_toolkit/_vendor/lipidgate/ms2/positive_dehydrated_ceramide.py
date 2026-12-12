"""Structural evidence for reviewed positive dehydrated ceramide references."""

ADDUCT = "[M+H-H2O]+"
BACKBONE_LOSS = "M+H-3H2O"
BACKBONE_TYPE = "C类碎片"
REQUIRED_LCB = frozenset({"LCB-H2O", "LCB-2H2O"})
REQUIRED_PRODUCTS = REQUIRED_LCB | {BACKBONE_LOSS}


def is_dehydrated_ceramide(record):
    return record.compound_class == "Cer" and record.adduct == ADDUCT
