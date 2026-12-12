from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Set

from .positive_hexosylceramide import HG_TYPES, SHEXCER_CLASSES, DIHEXOSYL_CORE_HG
from .positive_ganglioside import CLASSES as EXTENDED_GANGLIOSIDES, ADDUCTS as GANGLIOSIDE_ADDUCTS, NEU_NAMES, extended_glycan_names, MODIFIED_CLASSES, modified_core_hg_names, modified_fucose_evidence_names
from .positive_cer_sodium import GATE_NAME as CER_SODIUM_GATE, OTHER_NAMES as CER_SODIUM_OTHER
from .positive_dehydrated_ceramide import ADDUCT as CER_DEHYDRATED_ADDUCT, REQUIRED_PRODUCTS as CER_DEHYDRATED_PRODUCTS
from .headgroup_core import (
    EXTENDED_HEXNAC_PRODUCTS, GD1_LINKAGE_ADDUCT, GD1_LINKAGE_HG,
    MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS, OAC_NEUAC_PRODUCTS,
)
from .positive_gm3 import B1_NAME as GM3_NEUAC
from .positive_complex_ceramide import IPC_GATE,AHEX_CORE,AHEX_ACYL
from .positive_catalog_glycosphingolipid import CLASSES as CATALOG_GLYCOSPHINGOLIPIDS, signature_names as catalog_signature_names
from .positive_catalog_phosphoceramide import CLASSES as CATALOG_PHOSPHOCERAMIDES, gate_names as catalog_phosphoceramide_gate_names
from .positive_catalog_legacy_sphingolipid import (CLASSES as CATALOG_LEGACY_SPHINGOLIPIDS,
    required_names as catalog_legacy_required,alternative_names as catalog_legacy_alternatives,
    hg_minimum as catalog_legacy_hg_minimum)


@dataclass(frozen=True)
class SphingoRule:
    lipid_class: str
    adduct: str
    required_all: Set[str] = field(default_factory=set)
    required_any_groups: List[Set[str]] = field(default_factory=list)
    required_any_by_series: Dict[str, Set[str]] = field(default_factory=dict)
    required_type_any_groups: List[Set[str]] = field(default_factory=list)
    required_type_count_groups: List[tuple[Set[str], int]] = field(default_factory=list)
    required_type_count_any_groups: List[List[tuple[Set[str], int]]] = field(default_factory=list)
    required_type_fraction_groups: List[tuple[Set[str], float]] = field(default_factory=list)
    required_name_pattern_fraction_groups: List[tuple[str, float]] = field(default_factory=list)
    optional: Set[str] = field(default_factory=set)
    only_non_hydroxy_fa: bool = False
    prefer_d_series_if_ambiguous: bool = False
    allow_hg_only_fallback: bool = True
    allow_fah_only_fallback: bool = True


def _series_key(series: str) -> str:
    s = (series or "").strip().lower()
    if s.startswith("d"):
        return "d"
    if s.startswith("t"):
        return "t"
    if s.startswith("m"):
        return "m"
    return "other"


def validate_rule(rule: SphingoRule, fragment_names: Iterable[str], series: str) -> bool:
    names = {str(x).strip() for x in fragment_names}
    if not rule.required_all.issubset(names):
        return False

    for any_group in rule.required_any_groups:
        if not (any_group & names):
            return False

    key = _series_key(series)
    for series_key, any_group in rule.required_any_by_series.items():
        if series_key == key and not (any_group & names):
            return False
    return True


SPHINGOLIPID_RULEBOOK: Dict[str, SphingoRule] = {
    # New reference-standard coverage uses the existing phosphate-loss policy.
    # Neither water loss nor the precursor alone establishes S1P.
    "S1P_[M+H]+": SphingoRule(
        lipid_class="S1P",
        adduct="[M+H]+",
        required_all={"M+H-H3PO4"},
        required_type_count_groups=[({"Diagnostic_HG"}, 1)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "PE-Cer_[M+H]+": SphingoRule(
        lipid_class="PE-Cer",
        adduct="[M+H]+",
        required_all={"M+H-141", "LCB-2H2O"},
        required_type_fraction_groups=[({"Diagnostic_HG"}, 0.5), ({"LCB碎片"}, 0.5)],
        only_non_hydroxy_fa=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "ASM_[M+H]+": SphingoRule(
        lipid_class="ASM",
        adduct="[M+H]+",
        required_all={"[C5H15NO4P]+", "M+H-RCOOH(head-acyl)"},
        required_any_by_series={},
        optional=set(),
    ),

    # SM / LSM (positive mode)
    "SM_[M+H]+": SphingoRule(
        lipid_class="SM",
        adduct="[M+H]+",
        required_type_count_groups=[({"Diagnostic_HG"}, 1)],
        optional={"M+H-trimethylamine(-59)", "LCB", "LCB-H2O"},
        only_non_hydroxy_fa=True,
        prefer_d_series_if_ambiguous=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "LSM_[M+H]+": SphingoRule(
        lipid_class="LSM",
        adduct="[M+H]+",
        required_all={"[C5H15NO4P]+"},
        required_any_by_series={
            "m": {"LCB-H2O", "LCB-2H2O"},
            "d": {"LCB-H2O", "LCB-2H2O"},
            "t": {"LCB-H2O", "LCB-2H2O"},
        },
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"LCB碎片"},
        ],
        optional={"M+H-H2O", "M+H-trimethylamine(-59)"},
        only_non_hydroxy_fa=True,
        prefer_d_series_if_ambiguous=True,
    ),
    "SM_[M+Na]+": SphingoRule(
        lipid_class="SM",
        adduct="[M+Na]+",
        required_type_count_groups=[
            ({"Diagnostic_HG"}, 2),
        ],
        optional={"[M+Na]+"},
        only_non_hydroxy_fa=True,
        prefer_d_series_if_ambiguous=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    # Cer (positive mode)
    "Cer_[M+Na]+": SphingoRule(
        lipid_class="Cer",
        adduct="[M+Na]+",
        required_all={CER_SODIUM_GATE},
        required_type_count_groups=[({"C类碎片"}, 1)],
        optional=set(CER_SODIUM_OTHER),
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "Cer_[M+H]+": SphingoRule(
        lipid_class="Cer",
        adduct="[M+H]+",
        required_type_fraction_groups=[({"LCB碎片"}, 0.5)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    f"Cer_{CER_DEHYDRATED_ADDUCT}": SphingoRule(
        lipid_class="Cer",
        adduct=CER_DEHYDRATED_ADDUCT,
        required_all=set(CER_DEHYDRATED_PRODUCTS),
        required_type_count_groups=[({"LCB碎片"}, 2), ({"C类碎片"}, 1)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "Cer_[M-H]-": SphingoRule(
        lipid_class="Cer",
        adduct="[M-H]-",
        required_type_count_groups=[
            ({"Precursor Ion", "C类碎片"}, 2),
        ],
        required_type_count_any_groups=[
            [
                ({"LCB碎片"}, 2),
                ({"FA类碎片", "NAE碎片"}, 2),
            ],
        ],
        optional={"[RCOO]-", "[RCONH]-", "[RCOO-H2O]-", "[NAE-H]-"},
    ),
    "Cer_[M+CH3COO]-": SphingoRule(
        lipid_class="Cer",
        adduct="[M+CH3COO]-",
        required_type_count_groups=[
            ({"Precursor Ion", "C类碎片"}, 2),
        ],
        required_type_count_any_groups=[
            [
                ({"LCB碎片"}, 2),
                ({"FA类碎片", "NAE碎片"}, 2),
            ],
        ],
        optional={"[RCOO]-", "[RCONH]-", "[RCOO-H2O]-", "[NAE-H]-"},
    ),
    "Cer_[M+HCOO]-": SphingoRule(
        lipid_class="Cer",
        adduct="[M+HCOO]-",
        required_type_count_groups=[
            ({"Precursor Ion", "C类碎片"}, 2),
        ],
        required_type_count_any_groups=[
            [
                ({"LCB碎片"}, 2),
                ({"FA类碎片", "NAE碎片"}, 2),
            ],
        ],
        optional={"[RCOO]-", "[RCONH]-", "[RCOO-H2O]-", "[NAE-H]-"},
    ),

    "Hex3Cer_[M+H]+": SphingoRule(
        lipid_class="Hex3Cer",
        adduct="[M+H]+",
        required_type_fraction_groups=[(set(HG_TYPES), 0.5)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    "Gb4_[M+H]+": SphingoRule(
        lipid_class="Gb4",
        adduct="[M+H]+",
        required_type_count_groups=[({"Diagnostic_HG"}, 5)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    **{
        f"{compound_class}_[M+H]+": SphingoRule(
            lipid_class=compound_class,
            adduct="[M+H]+",
            required_type_count_groups=[({"Diagnostic_HG"}, 1)],
            allow_hg_only_fallback=False,
            allow_fah_only_fallback=False,
        )
        for compound_class in sorted(SHEXCER_CLASSES)
    },

    **{
        f"GD2_{adduct}": SphingoRule(
            lipid_class="GD2",
            adduct=adduct,
            required_any_groups=[
                {"Y0", "Z0"},
                {"Y1", "Y2beta", "Z2beta", "B3", "B4"} | ({"Z1"} if adduct == "[M+2H]2+" else set()),
                {"B1alpha"},
            ],
            required_type_fraction_groups=[({"Diagnostic_HG", "Diagnostic_B"}, 0.5)],
            only_non_hydroxy_fa=True,
            allow_hg_only_fallback=False,
            allow_fah_only_fallback=False,
        )
        for adduct in ("[M+H]+", "[M+2H]2+")
    },
    "SHexCer_[M+H-H2O]+": SphingoRule(
        lipid_class="SHexCer",
        adduct="[M+H-H2O]+",
        required_all={"M+H-H2O-H2SO4", "M+H-H2O-H2SO4-C6H10O5"},
        required_type_count_groups=[({"Diagnostic_HG"}, 2)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    **{
        f"{cls}_{adduct}": SphingoRule(
            lipid_class=cls,
            adduct=adduct,
            required_any_groups=[{"Y0", "Z0"}, {"B-NeuAc"},
                                 *([{"Z-Cer+Hex2"}, {"B-HexHexNAcNeuAc"}] if cls == "GQ1"
                                   else [set(EXTENDED_HEXNAC_PRODUCTS), set(OAC_NEUAC_PRODUCTS)])],
            required_type_count_groups=[({"Diagnostic_HG"}, 4)],
            allow_hg_only_fallback=False,
            allow_fah_only_fallback=False,
        )
        for cls, adduct in sorted(MODIFIED_TOTAL_GANGLIOSIDE_ADDUCTS)
    },
    # The two diagnostic fragment types share one HG admission pool.
    **{
        f"{compound_class}_{adduct}": SphingoRule(
            lipid_class=compound_class,
            adduct=adduct,
            required_any_groups=[{"Y0", "Z0"}, {"B1alpha"}, {"B2", "B3"}]
            if (compound_class, adduct) == ("GM2", "[M+H]+") else [],
            required_type_fraction_groups=[({"Diagnostic_HG", "Diagnostic_B"}, 0.5)],
            only_non_hydroxy_fa=True,
            allow_hg_only_fallback=False,
            allow_fah_only_fallback=False,
        )
        for compound_class, adduct in (
            ("GM2", "[M+H]+"), ("GM2", "[M+NH4]+"), ("GM3", "[M+H]+")
        )
    },
    "GM3_[M+2H]2+": SphingoRule(
        lipid_class="GM3",
        adduct="[M+2H]2+",
        required_any_groups=[
            {"M+H-C11H17NO8-2Hex", "M+H-C11H17NO8-2Hex-H2O"},
            {GM3_NEUAC, "[Neu5Ac+H-2H2O]+"},
        ],
        required_any_by_series={"d": {"LCB-H2O", "LCB-2H2O"}},
        required_type_fraction_groups=[({"Diagnostic_HG", "Diagnostic_B"}, 0.5)],
        only_non_hydroxy_fa=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "GM3_[M-H]-": SphingoRule(
        lipid_class="GM3",
        adduct="[M-H]-",
        required_all={"[C11H17O8N1-H]-"},
        required_type_any_groups=[
            {"Diagnostic_HG"},
        ],
        optional={"Neu5Ac fragment 87", "M-H-291", "[M-H]-", "LCB fragment P", "LCB fragment R"},
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    **{
        f"{cls}_{adduct}": SphingoRule(
            lipid_class=cls,adduct=adduct,
            required_any_groups=[{'Y0','Z0'},set(NEU_NAMES),*([set(extended_glycan_names(cls))] if cls!='GD3' else []),
                                 *([set(modified_core_hg_names(cls)),set(modified_fucose_evidence_names(cls))] if cls in MODIFIED_CLASSES else [])],
            required_type_count_groups=[({'Diagnostic_HG'},2),({'Diagnostic_B'},2)],
            allow_hg_only_fallback=False,allow_fah_only_fallback=False,
        )
        for cls in sorted(EXTENDED_GANGLIOSIDES) for adduct in GANGLIOSIDE_ADDUCTS
    },

    **{
        f"{cls}_{GD1_LINKAGE_ADDUCT}": SphingoRule(
            lipid_class=cls,
            adduct=GD1_LINKAGE_ADDUCT,
            required_any_groups=[set(products)],
            required_any_by_series={"d": {"LCB-H2O", "LCB-2H2O"}},
        )
        for cls, products in GD1_LINKAGE_HG.items()
    },

    "GQ1b_[M+2NH4]2+": SphingoRule(
        lipid_class="GQ1b",
        adduct="[M+2NH4]2+",
        required_all={"Reference-HG-657.2354"},
        required_any_by_series={
            "d": {"LCB-H2O", "LCB-2H2O"},
        },
        optional={"Reference-HG-366.1400"},
    ),

    "GT1b_[M+2NH4]2+": SphingoRule(
        lipid_class="GT1b",
        adduct="[M+2NH4]2+",
        required_all={"Reference-HG-657.2354"},
        required_any_by_series={
            "d": {"LCB-H2O", "LCB-2H2O"},
        },
        optional={"Reference-HG-366.1400"},
    ),

    # Acylated sugar and retained Cer products establish AHexCer. LCB intensity
    # confirms the reported chain composition separately, without an Other gate.
    "AHexCer_[M+H]+": SphingoRule(
        lipid_class="AHexCer",
        adduct="[M+H]+",
        required_any_groups=[set(AHEX_CORE),set(AHEX_ACYL)],
        required_type_count_groups=[({'Diagnostic_HG'},2)],
        optional={"[M+H]+", "M+H-H2O"},
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "AHexCer_[M+H-H2O]+": SphingoRule(
        lipid_class="AHexCer",adduct="[M+H-H2O]+",
        required_any_groups=[set(AHEX_CORE),set(AHEX_ACYL)],
        required_type_count_groups=[({'Diagnostic_HG'},2)],
        allow_hg_only_fallback=False,allow_fah_only_fallback=False,
    ),
    "PI-Cer_[M+H]+": SphingoRule(
        lipid_class="PI-Cer",adduct="[M+H]+",required_all={IPC_GATE},
        required_type_count_groups=[({'LCB碎片'},1)],
        allow_hg_only_fallback=False,allow_fah_only_fallback=False,
    ),
    "HexCer_[M+H]+": SphingoRule(
        lipid_class="HexCer",
        adduct="[M+H]+",
        required_type_count_groups=[({"Diagnostic_HG"}, 1)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "HexCer_[M-H]-": SphingoRule(
        lipid_class="HexCer",
        adduct="[M-H]-",
        required_type_fraction_groups=[
            ({"Diagnostic_HG"}, 0.5),
            ({"Diagnostic_FA"}, 0.5),
            ({"LCB碎片"}, 0.5),
        ],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "HexCer_[M+CH3COO]-": SphingoRule(
        lipid_class="HexCer",
        adduct="[M+CH3COO]-",
        required_type_fraction_groups=[
            ({"Diagnostic_HG"}, 0.5),
            ({"Diagnostic_FA"}, 0.5),
            ({"LCB碎片"}, 0.5),
        ],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "HexCer_[M+HCOO]-": SphingoRule(
        lipid_class="HexCer",
        adduct="[M+HCOO]-",
        required_type_fraction_groups=[
            ({"Diagnostic_HG"}, 0.5),
            ({"Diagnostic_FA"}, 0.5),
            ({"LCB碎片"}, 0.5),
        ],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    # LacCer / Hex2Cer (positive mode)
    "LacCer_[M+H]+": SphingoRule(
        lipid_class="LacCer",
        adduct="[M+H]+",
        required_any_groups=[set(DIHEXOSYL_CORE_HG)],
        required_type_count_groups=[({'Diagnostic_HG'},1)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "Hex2Cer_[M+H]+": SphingoRule(
        lipid_class="Hex2Cer",
        adduct="[M+H]+",
        required_any_groups=[set(DIHEXOSYL_CORE_HG)],
        required_type_count_groups=[({'Diagnostic_HG'},1)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),

    # Cer1P (positive mode)
    "Cer1P_[M+H]+": SphingoRule(
        lipid_class="Cer1P",
        adduct="[M+H]+",
        required_all={"M+H-H3PO4"},
        required_type_count_groups=[({"Diagnostic_HG"},1)],
        optional={"M+H-H2O", "LCB-H2O", "LCB-2H2O"},
        only_non_hydroxy_fa=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "Cer1P_[M+Na]+": SphingoRule(
        lipid_class="Cer1P",
        adduct="[M+Na]+",
        required_all={"M+Na-H3PO4"},
        required_type_count_groups=[({"Diagnostic_HG"},1)],
        optional={"M+Na-H2O", "M+Na-H3PO4-H2O", "M+Na-H2NaPO4", "[M+Na]+"},
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
    "Cer1P_[M-H]-": SphingoRule(
        lipid_class="Cer1P",
        adduct="[M-H]-",
        required_type_any_groups=[
            {"Diagnostic_HG"},
        ],
        optional={"PO3-", "H2PO4-", "NL_Ketene-H2O", "[M-H]-", "M-H-H2O"},
        only_non_hydroxy_fa=True,
    ),

    # SM (negative mode)
    "SM_[M+CH3COO]-": SphingoRule(
        lipid_class="SM",
        adduct="[M+CH3COO]-",
        required_any_groups=[
            {"[C4H11NO4P]-", "M-CH3"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
        ],
        optional={"[M+CH3COO]-", "PO3-"},
        only_non_hydroxy_fa=True,
        prefer_d_series_if_ambiguous=True,
    ),
    "SM_[M+HCOO]-": SphingoRule(
        lipid_class="SM",
        adduct="[M+HCOO]-",
        required_any_groups=[
            {"[C4H11NO4P]-", "M-CH3"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
        ],
        optional={"[M+HCOO]-", "PO3-"},
        only_non_hydroxy_fa=True,
        prefer_d_series_if_ambiguous=True,
    ),

    # AHexCer / PE-Cer / PI-Cer / SL (negative mode)
    **{
        f"AHexCer_{adduct}": SphingoRule(
            lipid_class="AHexCer", adduct=adduct,
            required_all={"[Cer-H]-"},
            required_type_any_groups=[{"Diagnostic_FA"}, {"Diagnostic_FA_Loss"}],
            allow_hg_only_fallback=False, allow_fah_only_fallback=False,
        )
        for adduct in ("[M+CH3COO]-", "[M+HCOO]-")
    },
    "PE-Cer_[M-H]-": SphingoRule(
        lipid_class="PE-Cer",
        adduct="[M-H]-",
        required_any_groups=[
            {"PO3-", "H2PO4-", "[C2H7NO4P]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA", "Diagnostic_FA_Loss", "C类碎片"},
        ],
    ),
    "PE-Cer+O_[M-H]-": SphingoRule(
        lipid_class="PE-Cer+O",
        adduct="[M-H]-",
        required_any_groups=[
            {"PO3-", "H2PO4-", "[C2H7NO4P]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA", "Diagnostic_FA_Loss", "C类碎片"},
        ],
    ),
    "PI-Cer_[M-H]-": SphingoRule(
        lipid_class="PI-Cer",
        adduct="[M-H]-",
        required_any_groups=[
            {"[C6H8O7P]-", "[C6H10O8P]-", "[C6H12O9P]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA", "Diagnostic_FA_Loss", "C类碎片"},
        ],
    ),
    "PI-Cer+O_[M-H]-": SphingoRule(
        lipid_class="PI-Cer+O",
        adduct="[M-H]-",
        required_any_groups=[
            {"[C6H8O7P]-", "[C6H10O8P]-", "[C6H12O9P]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA", "Diagnostic_FA_Loss", "C类碎片"},
        ],
    ),
    "SL_[M-H]-": SphingoRule(
        lipid_class="SL",
        adduct="[M-H]-",
        required_any_groups=[
            {"[SO3]-", "[HSO3]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA"},
        ],
    ),
    "SL+O_[M-H]-": SphingoRule(
        lipid_class="SL+O",
        adduct="[M-H]-",
        required_any_groups=[
            {"[SO3]-", "[HSO3]-"},
        ],
        required_type_any_groups=[
            {"Diagnostic_HG"},
            {"Diagnostic_FA", "Diagnostic_FA_Loss"},
        ],
    ),

    # SPB (positive mode)
    "SPB_[M+H]+": SphingoRule(
        lipid_class="SPB",
        adduct="[M+H]+",
        required_type_fraction_groups=[({"LCB碎片"}, 0.5)],
        only_non_hydroxy_fa=True,
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    ),
}

for _catalog_class in CATALOG_LEGACY_SPHINGOLIPIDS:
    _alternatives=catalog_legacy_alternatives(_catalog_class)
    SPHINGOLIPID_RULEBOOK[f"{_catalog_class}_[M+H]+"] = SphingoRule(
        lipid_class=_catalog_class,adduct="[M+H]+",required_all=set(catalog_legacy_required(_catalog_class)),
        required_any_groups=[set(_alternatives)] if _alternatives else [],
        required_type_count_groups=[({"Diagnostic_HG"},catalog_legacy_hg_minimum(_catalog_class))],
        allow_hg_only_fallback=False,allow_fah_only_fallback=False,
    )


for _catalog_class in CATALOG_PHOSPHOCERAMIDES:
    SPHINGOLIPID_RULEBOOK[f"{_catalog_class}_[M+H]+"] = SphingoRule(
        lipid_class=_catalog_class,adduct="[M+H]+",
        required_all=set(catalog_phosphoceramide_gate_names(_catalog_class)),
        required_type_count_groups=[({"Diagnostic_HG"},len(catalog_phosphoceramide_gate_names(_catalog_class)))],
        allow_hg_only_fallback=False,allow_fah_only_fallback=False,
    )


for _catalog_class in CATALOG_GLYCOSPHINGOLIPIDS:
    SPHINGOLIPID_RULEBOOK[f"{_catalog_class}_[M+H]+"] = SphingoRule(
        lipid_class=_catalog_class,
        adduct="[M+H]+",
        required_all={"Y0", "Z0"},
        required_any_groups=[set(catalog_signature_names(_catalog_class))],
        required_type_count_groups=[({"Diagnostic_HG"}, 2), ({"Diagnostic_B"}, 2)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    )


for _eo_class in ("Cer-esterified",):
    SPHINGOLIPID_RULEBOOK[f"{_eo_class}_[M+H]+"] = SphingoRule(
        lipid_class=_eo_class,
        adduct="[M+H]+",
        required_type_fraction_groups=[
            ({"Diagnostic_FA_Loss"}, 0.5),
            ({"LCB碎片"}, 0.5),
        ],
        required_type_count_groups=[({"LCB碎片"}, 2)],
        allow_hg_only_fallback=False,
        allow_fah_only_fallback=False,
    )
    for _eo_adduct in ("[M-H]-", "[M+HCOO]-", "[M+CH3COO]-"):
        SPHINGOLIPID_RULEBOOK[f"{_eo_class}_{_eo_adduct}"] = SphingoRule(
            lipid_class=_eo_class,
            adduct=_eo_adduct,
            required_all={"[M-H]-"} if _eo_adduct != "[M-H]-" else set(),
            # Scoring combines both FA interpretations in FAH, but the gate
            # keeps the outer-FA 2/3 requirement independent of mandatory T.
            required_name_pattern_fraction_groups=[
                (r"^(?:\[RCOO\]-|M-H-RCOOH|M-H-ketene)\(", 0.5),
                (r"^T ion \(omega-hydroxy ", 1.0),
            ],
            allow_hg_only_fallback=False,
            allow_fah_only_fallback=False,
        )
