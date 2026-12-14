"""Preserve complete MS2 evidence when a JSON cell exceeds Excel's limit."""
import gzip
import hashlib
import json
import re
from pathlib import Path
import shutil
from tempfile import NamedTemporaryFile, TemporaryDirectory
from collections.abc import Mapping

from openpyxl import load_workbook
from openpyxl.comments import Comment
from openpyxl.styles import Alignment, Border, Font, NamedStyle, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd

from .io_utils import _atomic_output_path, identification_excel_writer, write_excel_atomic
from .library_catalog import LIPID_NAME_COLUMNS, normalize_result_names, reported_library_name, reported_parameter
from .fragment_nomenclature import FRAGMENT_COLUMNS, canonical_evidence


PRIMARY_SHEETS = ("annotations", "spectrum_matches", "parameters")
REPORT_DETAILS = frozenset({"samples", "area_sources", "ecn_review", "report_settings"})
SUPPORT_SHEETS = frozenset({"features", "spectrum_audit", "input_files", "long_text"}) | REPORT_DETAILS
DISPLAY_DECIMALS = {
    **dict.fromkeys(("observed_mz", "target", "feature_mz", "precursor_mz", "precursor_mz_raw",
                     "precursor_ms1_mz", "apex_mz", "mz_min", "mz_max", "target_mz"), 4),
    **dict.fromkeys(("apex_rt_min", "observed_rt", "RT", "ms2_rt_min", "rt_minutes", "xcms_rt_min",
                     "precursor_ms1_rt_raw_min", "rt_min", "rt_max", "ecn_rt_min"), 3),
}


SCAN_ID_DTYPES = {name: str for name in (
    'xcms_peak_id', 'scan_id', 'native_scan_id', 'apex_native_scan_id', 'ms2_scan_id', 'preceding_ms1_native_id',
    'MS2 Scan',
)}


def _xlsx_destination(path):
    path = Path(path)
    if path.suffix.lower() != '.xlsx':
        raise ValueError('The results workbook must have an .xlsx extension.')
    return path


def _preserve_long_text(tables):
    """Store overflow inside the workbook, so copies remain self-contained."""
    chunks = {}
    for frame in tables.values():
        for column in frame.select_dtypes(include=['object', 'string']).columns:
            for index, value in frame[column].items():
                if isinstance(value, (list, tuple, dict)):
                    value = str(value)
                if not isinstance(value, str) or len(value) <= 32767:
                    continue
                key = hashlib.sha256(value.encode('utf-8')).hexdigest()
                if key not in chunks:
                    chunks[key] = [(key, i // 16000 + 1, value[i:i+16000])
                                   for i in range(0, len(value), 16000)]
                frame.at[index, column] = json.dumps({'long_text_sha256': key}, separators=(',', ':'))
    if chunks:
        if any(name.casefold() == 'long_text' for name in tables):
            raise ValueError('The long_text worksheet is reserved for oversized cells.')
        tables['long_text'] = pd.DataFrame(
            [row for parts in chunks.values() for row in parts],
            columns=['sha256', 'part', 'text'])


def _prepare_evidence_tables(tables, path, *, external_evidence=False):
    path=Path(path)
    # Workbooks omit the DataFrame index. Give each row a unique position so
    # duplicate labels cannot attach one candidate's evidence to another.
    prepared={name: normalize_result_names(data.reset_index(drop=True)) for name,data in tables.items()}
    evidence={}
    external_indices={name: [] for name in tables}
    for name,output in prepared.items():
        if 'ms2_evidence_json' not in output:
            continue
        for index,value in output['ms2_evidence_json'].items():
            if isinstance(value,str) and (external_evidence or len(value)>32767):
                key=hashlib.sha256(value.encode('utf-8')).hexdigest()
                evidence[key]=value
                output.loc[index,'ms2_evidence_json']=json.dumps({'external_evidence_sha256':key},separators=(',',':'))
                output.loc[index,'evidence_sha256']=key
                external_indices[name].append(index)
    _preserve_long_text(prepared)
    created=None
    if evidence:
        payload=json.dumps(evidence,ensure_ascii=False,sort_keys=True,separators=(',',':')).encode('utf-8')
        digest=hashlib.sha256(payload).hexdigest()
        sidecar=path.parent/f'ms2-evidence-{digest[:16]}.json.gz'
        path.parent.mkdir(parents=True,exist_ok=True)
        if sidecar.exists():
            if gzip.decompress(sidecar.read_bytes())!=payload:
                raise ValueError('An existing evidence file has different contents')
        else:
            with sidecar.open('xb') as handle:handle.write(gzip.compress(payload,mtime=0))
            created=sidecar
        for name,indices in external_indices.items():
            if indices:
                prepared[name].loc[prepared[name].index.isin(indices),'evidence_file']=sidecar.name
    return prepared,created


def write_identifications(data,path):
    path=_xlsx_destination(path)
    prepared,created=_prepare_evidence_tables({'Sheet1': data},path)
    try:
        if len(prepared) == 1:
            write_excel_atomic(prepared['Sheet1'], path, index=False, literal_strings=True)
        else:
            _write_prepared_workbook(prepared, path)
    except BaseException:
        if created is not None and created.resolve().parent==path.resolve().parent:
            created.unlink(missing_ok=True)
        raise
    return path


def write_identification_workbook(tables, path, *, external_evidence=False):
    """Atomically export all result tables with one complete shared evidence file."""
    path=_xlsx_destination(path)
    prepared,created=_prepare_evidence_tables(tables,path,external_evidence=external_evidence)
    try:
        _write_prepared_workbook(prepared, path)
    except BaseException:
        if created is not None:
            created.unlink(missing_ok=True)
        raise
    return path


_RULE = Side(style="thin", color="D4DEE6")
_HEADER_RULE = Side(style="thin", color="AABCCB")
_CELL_BORDER = Border(left=_RULE, right=_RULE, top=_RULE, bottom=_RULE)
_HEADER_BORDER = Border(left=_HEADER_RULE, right=_HEADER_RULE, top=_HEADER_RULE, bottom=_HEADER_RULE)


# Raw peak and spectrum rows keep their original evidence for reopening in the
# desktop application. Only the review columns need to be visible in Excel.
_ACQUISITION_COLUMNS = {
    "lipid_name": 30, "adduct": 15, "observed_mz": 16, "apex_rt_min": 16, "observed_rt": 16,
    "total_score": 15, "possible_isotope": 25, "matched_fragment_count": 24, "ppm_error": 14, "peak_area": 18,
    "rank": 10, "source_file": 28, "association_status": 25,
}


def _format_acquisition_sheet(sheet, columns):
    """Limit the initial view without losing scan IDs, peak bounds or evidence."""
    if "lipid_name" not in columns:
        return
    for i, key in enumerate(columns, 1):
        dimension = sheet.column_dimensions[get_column_letter(i)]
        dimension.hidden = key not in _ACQUISITION_COLUMNS
        if not dimension.hidden:
            dimension.width = _ACQUISITION_COLUMNS[key]
        header = sheet.cell(1, i)
        header.border = _HEADER_BORDER
        header.font = Font(name="Calibri", size=11, color="233B50", bold=True)
        header.fill = PatternFill("solid", fgColor="EAF0F5")
        header.alignment = Alignment(vertical="center", wrap_text=True)
    visible = sum(key in _ACQUISITION_COLUMNS for key in columns)
    for row in sheet.iter_rows(min_row=2, max_col=visible):
        for cell in row:
            cell.border = _CELL_BORDER
    sheet.row_dimensions[1].height = 32
    sheet.freeze_panes = "B2"
    sheet.auto_filter.ref = sheet.dimensions


def _write_prepared_workbook(prepared, path):
    temporary = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, prefix='.sphingolipid_result_', suffix='.xlsx', delete=False) as handle:
            temporary = Path(handle.name)
        with identification_excel_writer(temporary) as writer:
            acquisition = set(PRIMARY_SHEETS).issubset(prepared)
            for name, data in prepared.items():
                compact_view = acquisition and name in ("annotations", "spectrum_matches") and "lipid_name" in data
                if compact_view:
                    front = [key for key in _ACQUISITION_COLUMNS if key in data]
                    data = data[front + [key for key in data if key not in front]]
                data.to_excel(writer, sheet_name=name, index=False)
                if compact_view:
                    _format_acquisition_sheet(writer.sheets[name], data.columns)
                if acquisition:
                    sheet = writer.sheets[name]
                    if name in SUPPORT_SHEETS:
                        sheet.sheet_state = "hidden"
                    for i, key in enumerate(data.columns, start=1):
                        if key in DISPLAY_DECIMALS:
                            fmt = "0." + "0" * DISPLAY_DECIMALS[key]
                            for cell in sheet[get_column_letter(i)][1:]:
                                cell.number_format = fmt
            if acquisition and prepared["annotations"].empty and not prepared["spectrum_matches"].empty:
                writer.book.active = writer.sheets["spectrum_matches"]
        temporary.replace(path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def _file_digest(path: Path) -> bytes:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.digest()


def workbook_stamp(path: Path) -> tuple[int, int, int]:
    stat = path.stat()
    return stat.st_size, stat.st_mtime_ns, stat.st_ino


def _format_identification_table(sheet, ms1_only=None):
    """Keep the table flat and filterable while matching the annotation supplement."""
    import textwrap

    widths = {'Annotation': 34, 'Major Class': 25, 'Subclass': 19, 'Formula': 22, 'Adduct': 19,
              'Sample': 29, 'Mass Error (ppm)': 17, 'Possible parent ion': 48, 'Suspected isotope': 32,
              'Matched Fragments (m/z)': 45, 'Fragment Assignments': 56,
              'Equation': 34, 'RT Verification': 21, 'RT Source': 18}
    formats = {'Observed m/z': '0.0000', 'Theoretical m/z': '0.0000', 'Mass Error (ppm)': '0.00',
               'Apex RT (min)': '0.000', 'MS2 RT (min)': '0.000', 'MS/MS Score': '0.00',
               'Peak Area': '#,##0.00', 'R^2': '0.0000',
               'TheorRT(min)': '0.000', 'ΔRT(min)': '0.000', 'δRT(%)': '0.00'}
    head = Font(name='Calibri', size=11, bold=True, color='233B50')
    body = Font(name='Calibri', size=11, color='20384B')
    band = PatternFill('solid', fgColor='EEF3F8')
    center = Alignment(horizontal='center', vertical='center', wrap_text=True)
    label = Alignment(vertical='center', wrap_text=True)
    number = Alignment(horizontal='right', vertical='center')
    # Preserve the origin of aligned areas without a visible font change or extra columns.
    aligned_style = 'Aligned MS1'
    if ms1_only is not None and aligned_style not in sheet.parent.named_styles:
        sheet.parent.add_named_style(NamedStyle(name=aligned_style, font=body, alignment=number,
                                               border=_CELL_BORDER, number_format=formats['Peak Area']))
    shades = {status: PatternFill('solid', fgColor=color) for status, color in (
        ('ECN Verified', 'E8F5E9'), ('IUP Verified', 'EAF2FA'), ('Outside window', 'FCEDE7'), ('IUP Failed', 'FCEDE7'))}
    columns = []
    for cell in sheet[1]:
        name = cell.value
        width = widths.get(name, min(44, max(16, len(name) + 5)))
        sheet.column_dimensions[cell.column_letter].width = width
        cell.font, cell.fill, cell.alignment, cell.border = head, band, center, _HEADER_BORDER
        if name == 'Possible parent ion':
            cell.comment = Comment(
                'A coeluting parent ion may explain this signal. The class and measured m/z are shown.',
                'SphinGOlipID')
        if ms1_only is not None and ' | ' in name:
            cell.comment = Comment('Measured peak area. The Aligned MS1 cell style identifies an aligned '
                                   'peak without an MS/MS identification in this sample.', 'SphinGOlipID')
        columns.append((name, int(width * .9)))
    sheet.row_dimensions[1].height = 31
    for index, row in enumerate(sheet.iter_rows(min_row=2)):
        lines = 1
        peers = set() if ms1_only is None else set(str(ms1_only.iloc[index]).split(', '))
        for cell, (name, width) in zip(row, columns):
            cell.font, cell.border = body, _CELL_BORDER
            if name in formats:
                cell.number_format = formats[name]
            elif ' | ' in name:
                cell.number_format = formats['Peak Area']
                if name.split(' | ', 1)[0] in peers:
                    cell.style = aligned_style
            if name == 'RT Verification':
                cell.alignment = center
                if cell.value in shades:
                    cell.fill = shades[cell.value]
            elif isinstance(cell.value, str):
                cell.alignment = label
                lines = max(lines, len(textwrap.wrap(cell.value, width=width)))
            else:
                cell.alignment = number
        sheet.row_dimensions[row[0].row].height = min(405, 16 * lines + 5)
    sheet.print_title_rows = '1:1'
    sheet.sheet_properties.pageSetUpPr.fitToPage = True
    sheet.page_setup.orientation = 'landscape'
    sheet.page_setup.fitToHeight = 0
    sheet.page_setup.fitToWidth = 1


def _split_long_columns(table):
    """Keep oversized text on the same sheet without silent Excel truncation."""
    columns = {}
    for name, column in table.items():
        if not (pd.api.types.is_object_dtype(column) or pd.api.types.is_string_dtype(column)):
            columns[name] = column
            continue
        lengths = column.map(lambda value: len(value) if isinstance(value, str) else 0)
        size = int(lengths.max()) if len(column) else 0
        if size <= 32767:
            columns[name] = column
            continue
        for start in range(0, size, 32767):
            key = name if not start else f'{name} ({start // 32767 + 1})'
            if start and key in table:
                raise ValueError(f'Duplicate continuation column: {key}')
            columns[key] = column.map(lambda value: value[start:start+32767] if isinstance(value, str)
                                      else (value if start == 0 else None))
    return pd.DataFrame(columns, index=table.index)


def write_annotation_table(table, path, *, source, expected_stamp, ms1_only=None):
    """Publish a single filterable worksheet without copying the acquisition bundle."""
    source, path = Path(source), _xlsx_destination(path)
    if source.resolve() == path.resolve() or (path.exists() and source.samefile(path)):
        raise ValueError('Save the annotation table as a new file.')
    if workbook_stamp(source) != expected_stamp:
        raise ValueError('The source workbook changed. Reopen ECN Review & Export.')
    table = _split_long_columns(table)
    if len(table) >= 1_048_576 or len(table.columns) > 16_384:
        raise ValueError('Annotation table exceeds the Excel size limit.')
    with _atomic_output_path(path) as temp:
        with identification_excel_writer(temp) as writer:
            table.to_excel(writer, sheet_name='identification_table', index=False)
            sheet = writer.sheets['identification_table']
            _format_identification_table(sheet, ms1_only)
            sheet.freeze_panes = 'B2'
            sheet.auto_filter.ref = sheet.dimensions
            sheet.sheet_view.showGridLines = False
        if workbook_stamp(source) != expected_stamp:
            raise ValueError('The source workbook changed. Reopen ECN Review & Export.')
    return path


def _write_report_sheets(workbook, tables: Mapping[str, pd.DataFrame]) -> None:
    tables = {name: data.reset_index(drop=True) for name, data in tables.items()}
    if any(name.casefold() == 'long_text' for name in tables):
        raise ValueError('The long_text worksheet is reserved for oversized cells.')
    _preserve_long_text(tables)
    # A fresh export of an existing review must not inherit decisions made for
    # the previous identification table. Only replace our own derived sheets.
    if ('identification_table' in tables and 'identification_table' in workbook
            and 'report_settings' in workbook and 'area_sources' in workbook
            and tuple(c.value for c in workbook['report_settings'][1]) == ('parameter', 'value')
            and 'source_workbook' in {row[0] for row in workbook['report_settings'].values}):
        for name in ('samples', 'area_sources', 'ecn_review', 'ecn_models', 'report_settings', 'aligned_features', 'rt_alignment'):
            if name in workbook and name not in tables:
                del workbook[name]
    if 'long_text' in tables and 'long_text' in workbook:
        sheet = workbook['long_text']
        if tuple(cell.value for cell in sheet[1]) != ('sha256', 'part', 'text'):
            raise ValueError('Invalid long_text worksheet.')
        stored = {row[0] for row in sheet.iter_rows(min_row=2, values_only=True)}
        for key, part, text in tables.pop('long_text').itertuples(index=False, name=None):
            if key not in stored:
                sheet.append([key, part, text])
                sheet.cell(sheet.max_row, 3).data_type = 's'
    formats = {'R^2': '0.0000', 'TheorRT(min)': '0.000', 'ΔRT(min)': '0.000', 'δRT(%)': '0.00'}
    formats.update({key: "0." + "0" * places for key, places in DISPLAY_DECIMALS.items()})
    for position, (name, data) in enumerate(tables.items()):
        if name in {'identification_table', 'ecn_review', 'ecn_models'}:
            data = data.drop(columns=['IUP Reference', 'iup_reference'], errors='ignore')
        if name in workbook:
            del workbook[name]
        if len(data) >= 1_048_576 or len(data.columns) > 16_384:
            raise ValueError(f'Worksheet exceeds the Excel size limit: {name}')
        sheet = workbook.create_sheet(name, index=position)
        if name == 'aligned_features':
            for field in data.columns:
                if field.endswith(' m/z'):
                    formats[field] = '0.0000'
                elif field.endswith(' RT (min)'):
                    formats[field] = '0.000'
                elif field.endswith(' Area'):
                    formats[field] = '#,##0.00'
        sheet.append(list(data.columns))
        number_formats = {i: formats[name] for i, name in enumerate(data.columns, 1) if name in formats}
        for cell in sheet[1]:
            cell.data_type = 's'
            cell.font = Font(bold=True)
            width = 40 if name == 'aligned_features' and cell.value.endswith(' MS/MS') else len(cell.value) + 3
            sheet.column_dimensions[get_column_letter(cell.column)].width = min(44, max(16, width))
        for row_number, row in enumerate(normalize_result_names(data.copy()).itertuples(index=False, name=None), 2):
            sheet.append([None if pd.isna(value) else value for value in row])
            # Looking up a whole row repeatedly recomputes the worksheet's
            # maximum column over all preceding cells on large feature grids.
            for col in range(1, len(row) + 1):
                cell = sheet.cell(row_number, col)
                if cell.data_type in {'f', 'e'}:
                    cell.data_type = 's'
                elif cell.column in number_formats and cell.value is not None:
                    cell.number_format = number_formats[cell.column]
        if name == 'identification_table':
            _format_identification_table(sheet)
        elif name in REPORT_DETAILS:
            sheet.sheet_state = 'hidden'
        sheet.freeze_panes = 'B2' if name == 'identification_table' else 'A2'
        sheet.auto_filter.ref = sheet.dimensions
    workbook.active = 0


def _upgrade_fragment_sidecars(references, retained_files, evidence, cell_updates, root, staging):
    """Keep signed pointers and fragment names consistent when exporting a legacy workbook."""
    for old_target, refs in references.items():
        origin, _ = evidence[old_target]
        try:
            with gzip.open(origin, 'rt', encoding='utf-8') as file:
                store = json.load(file)
        except (OSError, ValueError, EOFError) as exc:
            raise ValueError('Unreadable external fragment evidence.') from exc
        if not isinstance(store, dict):
            raise ValueError('Invalid fragment evidence store.')
        updated, mapped = {}, {}
        for _, _, _, _, key, cls, adduct in refs:
            context = (key, cls, adduct)
            if context in mapped:
                continue
            raw = store.get(key)
            if not isinstance(raw, str) or hashlib.sha256(raw.encode('utf-8')).hexdigest() != key:
                raise ValueError('The external fragment evidence failed its checksum.')
            canonical = canonical_evidence(raw, cls, adduct)
            new_key = hashlib.sha256(canonical.encode('utf-8')).hexdigest()
            updated[new_key] = canonical
            mapped[context] = new_key
        if all(context[0] == key for context, key in mapped.items()):
            continue
        data = json.dumps(updated, ensure_ascii=False, sort_keys=True, separators=(',', ':')).encode('utf-8')
        name = f'ms2-evidence-{hashlib.sha256(data).hexdigest()[:16]}.json.gz'
        staged = staging / name
        staged.write_bytes(gzip.compress(data, mtime=0))
        if old_target not in retained_files:
            del evidence[old_target]
        evidence[root / name] = (staged, _file_digest(staged))
        for sheet, file_cell, ref_cell, hash_cell, key, cls, adduct in refs:
            new_key = mapped[key, cls, adduct]
            pointer = json.dumps({'external_evidence_sha256': new_key}, separators=(',', ':'))
            cell_updates.extend([(sheet, file_cell, name), (sheet, ref_cell, pointer)])
            if hash_cell:
                cell_updates.append((sheet, hash_cell, new_key))


def copy_identification_bundle(source: str | Path, destination: str | Path, *,
                               report_tables: Mapping[str, pd.DataFrame] | None = None,
                               expected_stamp: tuple[int, int, int] | None = None) -> Path:
    """Save all worksheets and referenced evidence, publishing the XLSX last.

    Localize external evidence, normalize legacy lipid names and optionally
    append derived worksheets. Preserve the original workbook bytes when no
    worksheet changes are needed.
    """
    source, destination = Path(source), _xlsx_destination(destination)
    same_path = source.resolve() == destination.resolve()
    if same_path and report_tables:
        raise ValueError('Save the annotation table as a new file.')
    if expected_stamp is not None and workbook_stamp(source) != expected_stamp:
        raise ValueError('The source workbook changed. Reopen ECN Review & Export.')
    root = destination.parent.resolve()
    evidence = {}
    digests = {}
    cell_updates = []
    references = {}
    retained_files = set()
    workbook = load_workbook(source, read_only=True)
    try:
        for sheet in workbook.worksheets:
            rows = sheet.iter_rows()
            header = next(rows, ())
            columns = [index for index, cell in enumerate(header) if cell.value == 'evidence_file']
            names = [i for i, cell in enumerate(header) if cell.value in LIPID_NAME_COLUMNS]
            positions = {cell.value: i for i, cell in enumerate(header)}
            fragments = FRAGMENT_COLUMNS.keys() & positions.keys()
            has_parameters = {'parameter', 'value'} <= positions.keys()
            if not columns and not names and not has_parameters and not fragments:
                continue
            for row in rows:
                cls = row[positions['compound_class']].value if 'compound_class' in positions else ''
                if not cls and 'lipid_name' in positions:
                    cls = str(row[positions['lipid_name']].value).split('(', 1)[0]
                adduct = row[positions['adduct']].value if 'adduct' in positions else ''
                if has_parameters:
                    cell = row[positions['value']]
                    value = reported_parameter(row[positions['parameter']].value, cell.value)
                    if value != cell.value:
                        cell_updates.append((sheet.title, cell.coordinate, value))
                for column in names:
                    cell = row[column]
                    if cell.data_type == 's' and (name := reported_library_name(cell.value)) != cell.value:
                        cell_updates.append((sheet.title, cell.coordinate, name))
                for key in fragments:
                    cell = row[positions[key]]
                    if cell.data_type == 's':
                        value = FRAGMENT_COLUMNS[key](reported_library_name(cell.value) if key == 'matched_fragments'
                                                      else cell.value, cls, adduct)
                        if value != cell.value:
                            cell_updates.append((sheet.title, cell.coordinate, value))
                ref = row[positions['ms2_evidence_json']] if 'ms2_evidence_json' in positions else None
                checksum = row[positions['evidence_sha256']] if 'evidence_sha256' in positions else None
                key = None
                if ref and isinstance(ref.value, str) and 'external_evidence_sha256' in ref.value:
                    key = json.loads(ref.value).get('external_evidence_sha256')
                    if not isinstance(key, str) or not re.fullmatch(r'[a-f0-9]{64}', key):
                        raise ValueError('Invalid external fragment evidence checksum.')
                    if checksum and checksum.value not in (None, '', key):
                        raise ValueError('Fragment evidence checksums disagree.')
                    if not any(row[j].value and str(row[j].value).strip() for j in columns):
                        raise ValueError('Missing external evidence filename.')
                for column in columns:
                    cell = row[column]
                    if cell.value is None or not str(cell.value).strip():
                        continue
                    reference = Path(str(cell.value))
                    origin = (source.parent / reference).resolve()
                    if not origin.is_file():
                        raise FileNotFoundError(f'Missing fragment evidence file: {origin}')
                    if origin not in digests:
                        digests[origin] = _file_digest(origin)
                    digest = digests[origin]
                    target = (root / reference).resolve()
                    if reference.is_absolute() or not target.is_relative_to(root):
                        target = root / f'ms2-evidence-{digest.hex()[:16]}.json.gz'
                        cell_updates.append((sheet.title, cell.coordinate, target.name))
                    if target == destination.resolve():
                        raise ValueError('The workbook cannot overwrite its fragment evidence file.')
                    if target in evidence and evidence[target][1] != digest:
                        raise FileExistsError(f'Fragment evidence filename conflict: {target}')
                    if target.exists():
                        if target not in digests:
                            digests[target] = _file_digest(target)
                        if digests[target] != digest:
                            raise FileExistsError(f'A different fragment evidence file already exists: {target}')
                    evidence[target] = (origin, digest)
                    if key is not None:
                        references.setdefault(target, []).append(
                            (sheet.title, cell.coordinate, ref.coordinate, getattr(checksum, 'coordinate', None),
                             key, cls, adduct))
                        continue
                    if checksum and checksum.value not in (None, ''):
                        if digest.hex() != str(checksum.value).lower():
                            raise ValueError('External evidence file checksum mismatch.')
                    # Some older sheets point to the entire evidence file.
                    retained_files.add(target)
    finally:
        workbook.close()

    destination.parent.mkdir(parents=True, exist_ok=True)
    created = []
    try:
        with TemporaryDirectory(prefix='.sphingolipid_export_', dir=destination.parent) as temporary:
            staged = Path(temporary) / destination.name
            _upgrade_fragment_sidecars(references, retained_files, evidence, cell_updates, root, Path(temporary))
            if same_path:
                return destination
            shutil.copy2(source, staged)
            if cell_updates or report_tables:
                workbook = load_workbook(staged)
                try:
                    for sheet, coordinate, value in cell_updates:
                        workbook[sheet][coordinate] = value
                        workbook[sheet][coordinate].data_type = 's'
                    if report_tables:
                        _write_report_sheets(workbook, report_tables)
                    workbook.save(staged)
                finally:
                    workbook.close()
            for target, (origin, digest) in evidence.items():
                if target.exists():
                    if _file_digest(target) != digest:
                        raise FileExistsError(f'Fragment evidence file conflict while saving: {target}')
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with origin.open('rb') as reader, target.open('xb') as writer:
                    created.append(target)
                    shutil.copyfileobj(reader, writer)
                if _file_digest(target) != digest:
                    raise ValueError('Copied external evidence failed its checksum.')
                shutil.copystat(origin, target)
            if expected_stamp is not None and workbook_stamp(source) != expected_stamp:
                raise ValueError('The source workbook changed. Reopen ECN Review & Export.')
            staged.replace(destination)
    except BaseException:
        for target in created:
            target.unlink(missing_ok=True)
        raise
    return destination
