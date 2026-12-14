"""Presentation columns shared by direct and retention-time reviewed exports."""
from __future__ import annotations

import ast
from functools import lru_cache
from importlib.resources import files
import json
import math
import re

import pandas as pd

from .library_catalog import reported_library_name
from .source_fragments import PARENT_COLUMN
from .camera import ISOTOPE_COLUMN


REPORT_FIT_FIELDS = ('Fit Type', 'Equation', 'R^2', 'TheorRT(min)', 'ΔRT(min)', 'δRT(%)')
SPECTRAL_FIELDS = ('compound_class', 'library_species_name', 'library_formula', 'ppm_error',
                   'apex_intensity', 'matched_fragments', '实际mz', '碎片')


_MAJOR_CLASSES = {
    'Sphingoid bases': {'SPB', 'KetoSPB', 'S1P', 'N,N-dimethylSo'},
    'Ceramides': {'Cer', 'Cer1P'},
    'Sphingophospholipids': {'SM', 'ASM', 'LSM', 'LysoSM', 'Lyso-SM', 'CAEP', 'N-methylCAEP',
                            'N-methyl-CAEP', 'PE-Cer', 'PI-Cer', 'PG-Cer', 'Hex-IPC', 'MIP2C'},
    'Sulfonolipids': {'SL'},
}


def _major_class(subclass):
    base = subclass.removesuffix('+O')
    for label, members in _MAJOR_CLASSES.items():
        if base in members:
            return label
    if base.startswith(('Hex', 'SHex', 'AHex', 'Ac1Hex', 'Ac2Hex', 'Ac5Hex', 'Ac6Hex',
                        'GM', 'GA', 'GD', 'GT', 'GQ', 'Gb', 'Gal-Fuc-')):
        return 'Glycosphingolipids'
    return None


def _paired_fragments(row):
    # Keep the two columns in lockstep, including isobaric ions and labels with spaces.
    text = row.matched_fragments
    if isinstance(text, str) and text.strip():
        pairs = []
        for item in re.split(r';\s*(?=\d+\.\d+\b)', text):
            mass, _, label = item.strip().partition(' ')
            pairs.append((mass, label))
    else:
        try:
            masses, labels = (ast.literal_eval(value) if isinstance(value, str) else value
                              for value in (row['实际mz'], row['碎片']))
        except (ValueError, SyntaxError):
            return None, None
        if not isinstance(masses, (list, tuple)) or not isinstance(labels, (list, tuple)):
            return None, None
        if len(masses) != len(labels):
            raise ValueError('Matched fragment masses and labels have different lengths.')
        pairs = list(zip(masses, labels))
    ions = sorted(((float(mz), str(label)) for mz, label in pairs), key=lambda pair: pair[0])
    return ('; '.join(f'{mz:.4f}' for mz, _ in ions), '; '.join(label for _, label in ions))


def _library_formulas(rows, revision):
    """Recover missing formulas only from the exact library used for identification."""
    from .engine import IdentificationConfig, SphingolipidIdentifier

    formulas = rows.library_formula.copy().astype(object)
    missing = rows.loc[formulas.isna() & rows.theory.notna() & rows.theory.gt(0)]
    if missing.empty or not isinstance(revision, str):
        return formulas
    try:
        saved = json.loads(revision)
    except ValueError:
        return formulas
    current = json.loads(files('sphingolipid_toolkit').joinpath('data', 'library_revision.json').read_text('utf8'))
    modes = {sign for sign, key in (('+', 'positive'), ('-', 'negative'))
             if isinstance(saved, dict) and isinstance(saved.get(key), dict)
             and saved[key].get('index_sha256') == current[key]['index_sha256']}
    # This is an index lookup at the recorded reference mass, never a re-score.
    with SphingolipidIdentifier(IdentificationConfig(precursor_ppm=None, precursor_da=1e-6)) as library:
        @lru_cache(maxsize=8192)
        def lookup(polarity, mz, subclass, adduct, annotation, species):
            choices = {record.formula for record in library.find_candidates(mz, polarity=polarity)
                       if record.adduct == adduct and reported_library_name(record.compound_class) == subclass
                       and (reported_library_name(record.lipid_chain_name) == annotation
                            or reported_library_name(record.lipid_name) in (annotation, species))}
            return next(iter(choices)) if len(choices) == 1 else None

        for row in missing.loc[missing.polarity.isin(modes)].fillna({'library_species_name': ''}).itertuples():
            formulas.at[row.Index] = lookup(row.polarity, round(row.theory, 8), row.compound_class,
                                             row.adduct, row.lipid_name, row.library_species_name)
    return formulas


def identification_table(source, reviewed=None, trace=None, *, show_rt=True):
    """Present one acquisition per direct row or the representative of each retained area group."""
    rows = source.annotations
    if reviewed is not None:
        winners = trace.loc[trace.included].drop_duplicates('report_id').set_index('report_id')
        indices = winners.loc[reviewed.report_id, 'annotation_excel_row']
        rows = rows.set_index('annotation_excel_row').loc[indices]
    rows = rows.reset_index(drop=True)
    rows['compound_class'] = rows.compound_class.fillna(rows.lipid_name.map(lambda name: str(name).partition('(')[0]))
    # The engine stores signed (observed - library) / library * 1e6.
    ppm = pd.to_numeric(rows.ppm_error, errors='coerce')
    denominator = 1 + ppm / 1e6
    theory = rows.observed_mz.div(denominator.where(denominator.gt(0)))
    rows['theory'] = theory.where(theory.gt(0) & theory.lt(math.inf))
    fragments = [_paired_fragments(row) for _, row in rows.iterrows()]
    samples = source.samples.set_index('sample_id')
    names = samples.source_file.where(~samples.source_file.duplicated(keep=False), samples.area_column)
    multi = reviewed is not None and len(samples) > 1
    table = pd.DataFrame({
        'Annotation': rows.lipid_name,
        'Major Class': rows.compound_class.map(_major_class),
        'Subclass': rows.compound_class,
        'Formula': _library_formulas(rows, source.library_revision),
        'Adduct': rows.adduct,
        'Observed m/z': rows.observed_mz,
        'Theoretical m/z': rows.theory,
        'Mass Error (ppm)': ppm,
        'Apex RT (min)': rows.apex_rt_min,
        'MS2 RT (min)': rows.observed_rt,
        'MS/MS Score': rows.total_score,
        'Matched Fragments (m/z)': [mz for mz, _ in fragments],
        'Fragment Assignments': [labels for _, labels in fragments],
    })
    for key, title in [('possible_isotope', ISOTOPE_COLUMN), ('possible_isf', PARENT_COLUMN)]:
        flags = (rows if reviewed is None else reviewed).get(key)
        if flags is not None and flags.notna().any():
            table.insert(table.columns.get_loc('MS/MS Score') + 1, title, flags)
    if not multi:
        table.insert(1, 'Sample', rows.sample_id.map(names))
    if rows['rank'].gt(1).any():
        table['Rank'] = rows['rank']
    if reviewed is not None and show_rt:
        table['RT Source'] = rows.ecn_rt_source.map({'ms1_apex': 'MS1 apex', 'ms2_acquisition': 'MS2 acquisition'})
        for field in REPORT_FIT_FIELDS:
            table[field] = reviewed[field]
        table.insert(table.columns.get_loc('MS/MS Score') + 1, 'RT Verification', reviewed.ecn_status)
    if multi:
        return pd.concat([table, reviewed[list(samples.area_column)]], axis=1)
    table['Peak Area'] = rows.peak_area if reviewed is None else reviewed[samples.area_column.iloc[0]]
    return table
