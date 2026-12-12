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
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter
import pandas as pd

from .io_utils import identification_excel_writer, write_excel_atomic
from .library_catalog import LIPID_NAME_COLUMNS, normalize_result_names, reported_library_name, reported_parameter
from .fragment_nomenclature import FRAGMENT_COLUMNS, canonical_evidence


SCAN_ID_DTYPES = {name: str for name in (
    'xcms_peak_id', 'scan_id', 'native_scan_id', 'apex_native_scan_id', 'ms2_scan_id', 'preceding_ms1_native_id',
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


def _write_prepared_workbook(prepared, path):
    temporary = None
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=path.parent, prefix='.sphingolipid_result_', suffix='.xlsx', delete=False) as handle:
            temporary = Path(handle.name)
        with identification_excel_writer(temporary) as writer:
            for name, data in prepared.items():
                data.to_excel(writer, sheet_name=name, index=False)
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


def _write_report_sheets(workbook, tables: Mapping[str, pd.DataFrame]) -> None:
    tables = {name: data.reset_index(drop=True) for name, data in tables.items()}
    if any(name.casefold() == 'long_text' for name in tables):
        raise ValueError('The long_text worksheet is reserved for oversized cells.')
    _preserve_long_text(tables)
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
    for position, (name, data) in enumerate(tables.items()):
        if name in {'identification_table', 'ecn_review', 'ecn_models'}:
            data = data.drop(columns=['IUP Reference', 'iup_reference'], errors='ignore')
        if name in workbook:
            del workbook[name]
        if len(data) >= 1_048_576 or len(data.columns) > 16_384:
            raise ValueError(f'Worksheet exceeds the Excel size limit: {name}')
        sheet = workbook.create_sheet(name, index=position)
        sheet.append(list(data.columns))
        number_formats = {i: formats[name] for i, name in enumerate(data.columns, 1) if name in formats}
        for cell in sheet[1]:
            cell.data_type = 's'
            cell.font = Font(bold=True)
            sheet.column_dimensions[get_column_letter(cell.column)].width = min(44, max(16, len(cell.value) + 3))
        for row_number, row in enumerate(normalize_result_names(data.copy()).itertuples(index=False, name=None), 2):
            sheet.append([None if pd.isna(value) else value for value in row])
            for cell in sheet[row_number]:
                if cell.data_type in {'f', 'e'}:
                    cell.data_type = 's'
                elif cell.column in number_formats and cell.value is not None:
                    cell.number_format = number_formats[cell.column]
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
