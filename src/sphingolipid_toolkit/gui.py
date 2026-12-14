"""Desktop controls and result review for the SphinGOlipID MS2 workflow."""

from __future__ import annotations

import gc
import logging
import math
import queue
import threading
import tkinter as tk
from dataclasses import dataclass
from pathlib import Path
from time import monotonic
from tkinter import filedialog, font as tkfont, messagebox, ttk
from typing import Any, Mapping

import pandas as pd

from .gui_theme import (ALTERNATE, INK, MUTED, PANEL, SELECTION, UI_FONT, WARNING,
                        configure_desktop_style, display_scale, enable_windows_dpi, size_window)
from .targeted_list import TargetedListConfig, run_targeted_list
from .library_catalog import normalize_result_names
from .untargeted import UntargetedConfig, automatic_xcms_values, run_untargeted
from .result_writer import (DISPLAY_DECIMALS, PRIMARY_SHEETS, SUPPORT_SHEETS,
                            SCAN_ID_DTYPES, copy_identification_bundle, workbook_stamp)
from .scoring import add_standard_score_columns


APP_TITLE = "SphinGOlipID · Sphingolipid Identification"
UNTARGETED_MODE = "Untargeted (XCMS peak detection)"
TARGETED_MODE = "Targeted List (no XCMS)"
RESULT_PAGE_SIZE = 500

# Field, label, spinner bounds, increment, numeric type.
PARAMETERS = (
    ("fragment_ppm", "MS/MS tolerance", 0.1, 1000, 1, float),
    ("precursor_ppm", "MS1 tolerance", 0.1, 1000, 1, float),
    ("min_total_score", "Min. score (0–100)", 0, 100, 1, float),
    ("top_n", "Top-N per peak", 1, 1000, 1, int),
    ("peakwidth_min", "Min. peak width (s)", 0.1, 1000, 1, float),
    ("peakwidth_max", "Max. peak width (s)", 0.1, 1000, 1, float),
    ("noise", "Noise threshold (intensity)", 0, 1000000000, 100, float),
    ("snthresh", "Signal-to-noise (S/N)", 0.1, 10000, 1, float),
)
NAME_COLUMNS = ("lipid_name", "matched_name", "注释", "name", "annotation", "Lipid")
SCORE_COLUMNS = ("total_score", "总分数", "ms2_match_score", "匹配度分数")
FRACTIONAL_SCORE_COLUMNS = {"ms2_match_score", "匹配度分数"}
LEGACY_HEADINGS = {"实际mz": "Observed fragment m/z", "强度": "Intensity", "碎片": "Fragments",
                   "注释": "Annotation", "总分数": "Total score", "匹配度分数": "Match score",
                   "母离子": "Precursor ion", "强度总和": "Summed intensity",
                   "common_score": "Other score"}
RESULT_FIELDS = (
    (NAME_COLUMNS, "Lipid name", 210),
    (("adduct",), "Adduct", 84),
    (("observed_mz", "target"), "Precursor m/z", 116),
    (("apex_rt_min",), "Apex RT (min)", 112),
    (("total_score", "ms2_match_score", "匹配度分数"), "MS/MS score", 112),
    (("possible_isotope",), "Suspected isotope", 170),
    (("matched_fragment_count",), "Matched ions", 100),
    (("resolution_level",), "Annotation level", 125),
    (("observed_rt", "RT"), "MS2 RT (min)", 120),
    (("rank",), "Rank", 90),
    (("peak_area",), "Peak area", 125),
    (("apex_intensity", "signal_intensity", "Abund"), "Apex intensity", 120),
    (("feature_id", "xcms_peak_id"), "Feature ID", 120),
    (("source_file", "source_result_file"), "Source file", 180),
)
TABLE_DECIMALS = {**DISPLAY_DECIMALS, "Observed m/z": 4, "Theoretical m/z": 4,
                  "Apex RT (min)": 3, "MS2 RT (min)": 3, "TheorRT(min)": 3, "ΔRT(min)": 3,
                  "MS/MS Score": 2, "Mass Error (ppm)": 2, "δRT(%)": 2, "R^2": 4}
ASSOCIATION_LABELS = {
    "linked": "Linked",
    "no_confirmed_ms1": "No confirmed MS1",
    "no_local_features": "No XCMS peaks",
    "xcms_unavailable": "XCMS unavailable",
    "no_unique_local_peak": "No unique peak",
}
TOLERANCE_DEFAULTS = {
    "precursor_ppm": {"ppm": "10.0", "Da": "0.01"},
    "fragment_ppm": {"ppm": "20.0", "Da": "0.3"},
}
NUMERIC_RESULT_COLUMNS = {*TABLE_DECIMALS, *SCORE_COLUMNS, "rank", "matched_fragment_count", "peak_area",
                          "apex_intensity", "signal_intensity", "Abund", "passing_candidate_count"}
STAGES = (
    ("Detecting MS1 peaks", "Detecting MS1 peaks with XCMS"),
    ("Measuring MS1 peak apices", "Measuring MS1 peak apices"),
    ("Matching acquired MS2", "Matching MS/MS spectra"),
    ("Validating inputs", "Validating inputs"),
    ("Exporting results", "Writing results"),
)


@dataclass
class FileSelection:
    mzml_files: tuple[Path, ...] = ()
    output_file: Path | None = None
    target_lists: tuple[Path, ...] = ()


def parse_matching_parameters(values: Mapping[str, str], *, targeted: bool = False) -> dict[str, float | int]:
    """Validate user-entered values before creating a backend configuration."""
    parsed: dict[str, float | int] = {}
    if any(key in values for key in ('min_fragment_intensity','min_matched_fragments','min_match_score')):
        from .backend_policy import removed_backend
        removed_backend()
    for key,label,_low,_high,_step,numeric_type in (PARAMETERS[:4] if targeted else PARAMETERS):
        try:
            value = numeric_type(str(values[key]).strip())
        except (KeyError, TypeError, ValueError, OverflowError) as exc:
            unit = "an integer" if numeric_type is int else "a number"
            raise ValueError(f"Enter {unit} for {label}.") from exc
        if numeric_type is float and not math.isfinite(value):
            raise ValueError(f"Enter a finite value for {label}.")
        if key in {"fragment_ppm", "precursor_ppm"} and value <= 0:
            raise ValueError("Mass tolerances must be positive.")
        if key in {"peakwidth_min", "peakwidth_max", "snthresh"} and value <= 0:
            raise ValueError(f"{label} must be positive.")
        if key == "noise" and value < 0:
            raise ValueError("The noise threshold cannot be negative.")
        if key == "top_n" and value < 1:
            raise ValueError(f"{label} must be a positive integer.")
        if key == 'min_total_score' and not 0 <= value <= 100:
            raise ValueError('The minimum score must be between 0 and 100.')
        parsed[key] = value
    if not targeted and parsed["peakwidth_min"] >= parsed["peakwidth_max"]:
        raise ValueError("Minimum peak width must be less than maximum peak width (seconds).")
    return parsed


def filter_result_rows(
    frame: pd.DataFrame,
    query: str = "",
    min_score: float | None = None,
    sort_column: str | None = None,
    descending: bool = False,
) -> pd.DataFrame:
    """Use 0–100 display scores without changing scores or row identities."""
    view = frame
    if query.strip():
        columns = [column for column in (*NAME_COLUMNS, "Annotation") if column in view.columns] or list(view.columns)
        matches = pd.Series(False, index=view.index)
        for column in columns:
            matches |= view[column].astype("string").str.contains(
                query.strip(), case=False, regex=False, na=False
            )
        view = view.loc[matches]
    if min_score is not None:
        column = next((col for col in (*SCORE_COLUMNS, "MS/MS Score") if col in view.columns), None)
        if column is None:
            raise ValueError("This worksheet has no MS/MS score column.")
        scores = pd.to_numeric(view[column], errors="coerce")
        if column in FRACTIONAL_SCORE_COLUMNS:
            scores = scores * 100
        view = view.loc[scores >= min_score]
    if sort_column in view.columns:
        values = view[sort_column]
        nonempty = values.notna() & values.astype(str).str.strip().ne("")
        numeric = pd.to_numeric(values, errors="coerce")
        sort_values = numeric if sort_column in NUMERIC_RESULT_COLUMNS or numeric.loc[nonempty].notna().all() else (
            values.astype("string").str.casefold().where(nonempty)
        )
        ordered = sort_values.sort_values(
            ascending=not descending, kind="stable", na_position="last"
        ).index
        view = view.loc[ordered]
    return view


class QueueLogHandler(logging.Handler):
    """Deliver logs and stage information to the Tk main thread."""

    def __init__(self, ui_queue: "queue.Queue[tuple[str, Any]]") -> None:
        super().__init__()
        self.ui_queue = ui_queue
        self.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%H:%M:%S"))

    def emit(self, record: logging.LogRecord) -> None:
        self.ui_queue.put(("log", (self.format(record), record.getMessage())))


class SphinGOlipIDApp:
    def __init__(self, root: tk.Tk) -> None:
        self.root = root
        self.root.title(APP_TITLE)
        size_window(root, 1240, 700, 1000, 640)
        self.scale = display_scale(root)
        self.root.protocol("WM_DELETE_WINDOW", self._on_close)

        self.selection = FileSelection()
        self.acidic_weights = {}
        self.workflow_mode = tk.StringVar(value=UNTARGETED_MODE)
        self.target_rt_tolerance = tk.StringVar(value="0.50")
        self.merge_duplicates = tk.BooleanVar(value=True)
        self.ui_queue: "queue.Queue[tuple[str, Any]]" = queue.Queue()
        self.running = False
        self.closed = False
        self.current_result: Path | None = None
        self.result_has_annotation_report = False
        self.result_stamp = None
        self.exporting_annotations = False
        self.result_sheet: str | None = None
        self.result_df = pd.DataFrame()
        self.filtered_results = pd.DataFrame()
        self.result_page = 0
        self.result_columns: list[str] = []
        self.column_titles: dict[str, str] = {}
        self.column_widths: dict[str, int] = {}
        self.sort_column: str | None = None
        self.sort_descending = False
        self.run_started = 0.0
        self.run_stage = "Preparing analysis"
        self.filter_after: str | None = None
        self.input_controls: list[ttk.Widget] = []

        self.path_vars = {key: tk.StringVar(value="Not selected") for key in FileSelection.__dataclass_fields__}
        self.parameter_vars = {
            key: tk.StringVar(value=str(UntargetedConfig.__dataclass_fields__[key].default))
            for key, *_rest in PARAMETERS
        }
        self.save_intermediate = tk.BooleanVar(value=False)
        self.fragment_unit = tk.StringVar(value="ppm")
        self.precursor_unit = tk.StringVar(value="ppm")
        self.units = {"fragment_ppm": self.fragment_unit, "precursor_ppm": self.precursor_unit}
        self._unit_values = {k: v.copy() for k, v in TOLERANCE_DEFAULTS.items()}
        self._previous_units = dict.fromkeys(self.units, "ppm")
        self.xcms_options = {}
        self.show_all_sheets = tk.BooleanVar(value=False)
        self.show_all_fields = tk.BooleanVar(value=False)
        self.workbook_sheets = []
        self.polarity_var = tk.StringVar(value="Positive")
        self.setup_status = tk.StringVar(value="Choose an input file and an output workbook.")
        self.run_status = tk.StringVar(value="Ready")
        self.result_path = tk.StringVar(value="No workbook open")
        self.result_sheet_var = tk.StringVar()
        self.result_summary = tk.StringVar(value="No results loaded")
        self.result_page_label = tk.StringVar()
        self.search_var = tk.StringVar()
        self.score_filter_var = tk.StringVar()
        self.filter_message = tk.StringVar()

        configure_desktop_style(self.root)
        self._load_images()
        self._build_shell()
        self._build_setup()
        self._build_results()
        self.workflow_mode.trace_add("write", self._switch_workflow)
        self._switch_workflow()
        for key, variable in self.units.items():
            variable.trace_add("write", lambda *_, k=key: self._change_unit(k))
        self.search_var.trace_add("write", self._schedule_filter)
        self.score_filter_var.trace_add("write", self._schedule_filter)
        self._refresh_selection_labels()
        self.queue_after = self.root.after(120, self._drain_queue)

    @property
    def asset_dir(self) -> Path:
        return Path(__file__).with_name("gui_assets")

    def px(self, value: int) -> int:
        return round(value * self.scale)

    def _load_images(self) -> None:
        try:
            self.root.iconphoto(True, tk.PhotoImage(file=str(self.asset_dir / "ICO_PC.png")))
        except tk.TclError:
            pass

    def _build_shell(self) -> None:
        px = self.px
        footer = ttk.Frame(self.root, style="Panel.TFrame", padding=(px(20), px(6)))
        footer.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Separator(self.root, orient=tk.HORIZONTAL).pack(side=tk.BOTTOM, fill=tk.X)
        self.progress = ttk.Progressbar(footer, mode="determinate", length=px(160))
        ttk.Label(footer, textvariable=self.run_status, style="Muted.Panel.TLabel").pack(side=tk.LEFT)

        self.notebook = ttk.Notebook(self.root, style="Workspace.TNotebook")
        self.notebook.pack(fill=tk.BOTH, expand=True)
        self.setup_page = ttk.Frame(self.notebook, padding=(px(22), px(16)))
        self.results_page = ttk.Frame(self.notebook, padding=(px(16), px(12)))
        self.notebook.add(self.setup_page, text="Analysis Setup")
        self.notebook.add(self.results_page, text="MS/MS Results")
        self.notebook.enable_traversal()
        # Reserve space before the first native tab for the application name.
        brand = ttk.Label(self.notebook, text="SphinGOlipID", style="Heading.TLabel")
        ttk.Style(self.root).configure("Workspace.TNotebook", tabmargins=(brand.winfo_reqwidth() + px(48), 0, 0, 0))
        brand.place(x=px(20), y=px(23), anchor="w")

    def _setup_section(self, row, title):
        px = self.px
        frame = ttk.Frame(self.setup_page, style="Panel.TFrame", padding=(px(16), px(13), px(16), px(17)))
        frame.grid(row=row, column=0, sticky="ew", pady=(px(12) if row else 0, 0))
        heading = ttk.Frame(frame, style="Panel.TFrame")
        heading.pack(fill=tk.X, pady=(0, px(8)))
        ttk.Label(heading, text=title, style="Section.Panel.TLabel").pack(side=tk.LEFT)
        body = ttk.Frame(frame, style="Panel.TFrame")
        body.pack(fill=tk.X)
        return frame, heading, body

    def _build_setup(self) -> None:
        px = self.px
        self.setup_page.columnconfigure(0, weight=1)
        _, heading, inputs = self._setup_section(0, "Files and output")
        ttk.Label(heading, textvariable=self.setup_status, style="Muted.Panel.TLabel").pack(side=tk.RIGHT)
        inputs.columnconfigure(1, weight=1)
        label_width = tkfont.Font(root=self.root, font=UI_FONT).measure("Output workbook") + px(26)
        inputs.columnconfigure(0, minsize=label_width)
        ttk.Label(inputs, text="Analysis mode", style="Panel.TLabel").grid(row=0, column=0, sticky="w")
        modes = ttk.Frame(inputs, style="Panel.TFrame")
        modes.grid(row=0, column=1, columnspan=2, sticky="ew")
        picker = ttk.Combobox(modes, textvariable=self.workflow_mode, values=(UNTARGETED_MODE, TARGETED_MODE),
                              width=36, state="readonly")
        picker.pack(side=tk.LEFT)
        ttk.Label(modes, text="Ion polarity", style="Panel.TLabel").pack(side=tk.LEFT, padx=(px(28), px(10)))
        polarity = ttk.Combobox(modes, textvariable=self.polarity_var, values=("Positive", "Negative"),
                                width=12, state="readonly")
        polarity.pack(side=tk.LEFT)
        self.input_controls.extend([picker, polarity])

        for row, (label, key, command, action) in enumerate((
            ("mzML files", "mzml_files", self._choose_mzml, "Select Files"),
            ("Output workbook", "output_file", self._choose_output_file, "Set Output"),
        ), 1):
            ttk.Label(inputs, text=label, style="Panel.TLabel").grid(row=row, column=0, sticky="w", pady=(px(7), 0))
            ttk.Entry(inputs, textvariable=self.path_vars[key], state="readonly").grid(
                row=row, column=1, sticky="ew", pady=(px(7), 0))
            button = ttk.Button(inputs, text=action, command=command, width=12, style="File.TButton")
            button.grid(row=row, column=2, padx=(px(10), 0), pady=(px(7), 0))
            self.input_controls.append(button)

        self.target_picker = ttk.Frame(inputs, style="Panel.TFrame")
        self.target_picker.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(px(7), 0))
        self.target_picker.columnconfigure(1, weight=1)
        self.target_picker.columnconfigure(0, minsize=label_width)
        ttk.Label(self.target_picker, text="Target lists", style="Panel.TLabel").grid(row=0, column=0, sticky="w")
        ttk.Entry(self.target_picker, textvariable=self.path_vars["target_lists"], state="readonly").grid(
            row=0, column=1, sticky="ew")
        for column, label, folder in ((2, "Select Files", False), (3, "Select Folder", True)):
            button = ttk.Button(self.target_picker, text=label, command=lambda f=folder: self._choose_targets(f),
                                width=12, style="File.TButton")
            button.grid(row=0, column=column, padx=(px(10), 0))
            self.input_controls.append(button)

        _, id_header, identification = self._setup_section(1, "MS/MS identification")
        weights = ttk.Button(id_header, text="Scoring Weights…", style="Quiet.TButton", command=self._edit_acidic_weights)
        weights.pack(side=tk.RIGHT)
        self.input_controls.append(weights)

        peak_section, peak_header, peaks = self._setup_section(2, "XCMS peak detection")
        check = ttk.Checkbutton(peak_header, text="Keep XCMS peak tables", variable=self.save_intermediate,
                                style="Panel.TCheckbutton")
        check.pack(side=tk.RIGHT)
        self.xcms_button = ttk.Button(peak_header, text="Advanced settings", style="Quiet.TButton",
                                      command=self._edit_xcms)
        self.xcms_button.pack(side=tk.RIGHT, padx=px(14))
        self.input_controls.extend([check, self.xcms_button])
        self.xcms_controls = [peak_section]
        for position, (key, label, low, high, step, _numeric_type) in enumerate(PARAMETERS):
            panel = identification if position < 4 else peaks
            col = position % 4
            panel.columnconfigure(col, weight=1, uniform="parameter")
            field = ttk.Frame(panel, style="Panel.TFrame")
            field.grid(row=0, column=col, sticky="ew", padx=(px(8) if col else 0, px(8) if col < 3 else 0))
            ttk.Label(field, text=label, style="Panel.TLabel").pack(anchor="w", pady=(0, px(5)))
            spinner = ttk.Spinbox(field, textvariable=self.parameter_vars[key],
                                  from_=low, to=high, increment=step, width=7)
            if key in self.units:
                unit = ttk.Combobox(field, textvariable=self.units[key], values=("ppm", "Da"), width=5, state="readonly")
                unit.pack(side=tk.RIGHT, padx=(px(6), 0))
                self.input_controls.append(unit)
                if key == "fragment_ppm":
                    self.fragment_spinner = spinner
                else:
                    self.precursor_spinner = spinner
            spinner.pack(side=tk.LEFT, fill=tk.X, expand=True)
            self.input_controls.append(spinner)

        self.target_controls, _, targets = self._setup_section(2, "Target list settings")
        ttk.Label(targets, text="Target RT tolerance (min)", style="Panel.TLabel").pack(side=tk.LEFT)
        rt = ttk.Spinbox(targets, textvariable=self.target_rt_tolerance, from_=.01, to=100, increment=.05, width=8)
        rt.pack(side=tk.LEFT, padx=(px(10), px(28)))
        merge = ttk.Checkbutton(targets, text="Merge duplicate targets", variable=self.merge_duplicates,
                                style="Panel.TCheckbutton")
        merge.pack(side=tk.LEFT)
        self.input_controls.extend([rt, merge])

        actions = ttk.Frame(self.setup_page)
        actions.grid(row=3, column=0, sticky="ew", pady=(px(16), 0))
        self.run_button = ttk.Button(actions, text="Run Analysis", command=self._start_run, style="Primary.TButton")
        self.run_button.pack(side=tk.RIGHT)
        self.setup_open_button = ttk.Button(actions, text="Open Results", command=self._choose_result_file)
        self.setup_open_button.pack(side=tk.RIGHT, padx=px(10))
        reset = ttk.Button(actions, text="Restore Defaults", command=self._reset_parameters)
        reset.pack(side=tk.RIGHT)
        self.input_controls.append(reset)
        self.input_hint = ttk.Label(actions, style="Muted.TLabel", wraplength=px(480), justify=tk.LEFT)
        self.input_hint.pack(side=tk.LEFT, fill=tk.X, expand=True)

    def _switch_workflow(self, *_args):
        targeted = self.workflow_mode.get() == TARGETED_MODE
        for widget in self.xcms_controls:
            widget.grid_remove() if targeted else widget.grid()
        for widget in (self.target_picker, self.target_controls):
            widget.grid() if targeted else widget.grid_remove()
        self.input_hint.configure(text="Use CSV or XLSX targets. MS2-only mzML files are supported."
                                  if targeted else "MS/MS hits without a linked peak are kept in spectrum_matches.")
        self._refresh_selection_labels()

    def _choose_targets(self, folder=False):
        if self.running:
            return
        if folder:
            directory = filedialog.askdirectory(parent=self.root, title="Select target-list folder")
            paths = (directory,) if directory else ()
        else:
            paths = filedialog.askopenfilenames(parent=self.root, title="Select target lists",
                                                filetypes=[("Target lists", "*.csv *.xlsx")])
        if paths:
            self.selection.target_lists = tuple(Path(path) for path in paths)
            self._refresh_selection_labels()

    def _build_results(self) -> None:
        page = self.results_page
        px = self.px
        top = ttk.Frame(page)
        top.pack(fill=tk.X)
        self.results_open_button = ttk.Button(top, text="Open Results", command=self._choose_result_file)
        self.results_open_button.pack(side=tk.LEFT)
        self.export_button = ttk.Button(top, text="Save Results As", command=self._save_current_result_as, state="disabled")
        self.export_button.pack(side=tk.LEFT, padx=(px(8), 0))
        self.ecn_button = ttk.Button(top, text="ECN Review & Export", command=self._open_ecn_report,
                                     state=tk.DISABLED, style="Primary.TButton")
        self.ecn_button.pack(side=tk.RIGHT)
        self.annotations_button = ttk.Button(top, text="Export Annotations", command=self._export_annotations,
                                             state=tk.DISABLED, style="File.TButton")
        self.annotations_button.pack(side=tk.RIGHT, padx=px(8))
        self.peak_button = ttk.Button(top, text="Review Peak & Spectrum", command=self._open_peak_review,
                                      state=tk.DISABLED)
        self.peak_button.pack(side=tk.RIGHT)
        path = ttk.Entry(top, textvariable=self.result_path, state="readonly", width=12)
        path.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=px(10))
        # Show the workbook name at the end of long paths; keep the full path selectable.
        path.bind("<Configure>", lambda _event: path.xview_moveto(1))
        self.result_path.trace_add("write", lambda *_: path.after_idle(path.xview_moveto, 1))

        filters = ttk.Frame(page, style="Panel.TFrame", padding=(px(12), px(10)))
        filters.pack(fill=tk.X, pady=(px(12), 0))
        ttk.Label(filters, text="Worksheet", style="Panel.TLabel").pack(side=tk.LEFT)
        self.result_sheet_picker = ttk.Combobox(filters, textvariable=self.result_sheet_var, width=20, state="disabled")
        self.result_sheet_picker.pack(side=tk.LEFT, padx=(px(8), px(20)))
        self.result_sheet_picker.bind("<<ComboboxSelected>>", self._change_result_sheet)
        self.all_sheets_button = ttk.Checkbutton(filters, text="All sheets", variable=self.show_all_sheets,
                                                  command=self._update_sheet_choices, style="Panel.TCheckbutton",
                                                  state=tk.DISABLED)
        self.all_sheets_button.pack(side=tk.LEFT, padx=(0, px(16)))
        ttk.Label(filters, text="Search", style="Panel.TLabel").pack(side=tk.LEFT)
        self.search_entry = ttk.Entry(filters, textvariable=self.search_var, width=10)
        self.search_entry.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(px(8), px(20)))
        ttk.Label(filters, text="Min. score", style="Panel.TLabel").pack(side=tk.LEFT)
        self.score_filter_entry = ttk.Spinbox(filters, textvariable=self.score_filter_var,
                                             from_=0, to=100, increment=5, width=7, state="disabled")
        self.score_filter_entry.pack(side=tk.LEFT, padx=px(8))
        ttk.Button(filters, text="Reset Filters", style="Quiet.TButton", command=self._reset_filters).pack(side=tk.LEFT)

        pagination = ttk.Frame(page)
        pagination.pack(side=tk.BOTTOM, fill=tk.X, pady=(px(8), 0))
        self.next_result_page = ttk.Button(pagination, text="Next", command=lambda: self._change_result_page(1), state=tk.DISABLED)
        self.next_result_page.pack(side=tk.RIGHT)
        ttk.Label(pagination, textvariable=self.result_page_label, style="Muted.TLabel").pack(side=tk.RIGHT, padx=px(8))
        self.previous_result_page = ttk.Button(pagination, text="Previous", command=lambda: self._change_result_page(-1), state=tk.DISABLED)
        self.previous_result_page.pack(side=tk.RIGHT)
        ttk.Label(pagination, textvariable=self.result_summary, style="Muted.TLabel").pack(side=tk.LEFT)
        ttk.Label(pagination, textvariable=self.filter_message, style="Muted.TLabel").pack(side=tk.LEFT, padx=px(8))

        panes = ttk.Panedwindow(page, orient=tk.HORIZONTAL)
        panes.pack(fill=tk.BOTH, expand=True, pady=(px(8), 0))
        table_frame = ttk.Frame(panes, width=px(615), style="Panel.TFrame")
        sidebar = ttk.Frame(panes, width=px(284))
        # Keep large sheets inside their own scrollable pane.
        table_frame.grid_propagate(False)
        sidebar.grid_propagate(False)
        panes.add(table_frame, weight=4)
        panes.add(sidebar, weight=1)
        table_frame.rowconfigure(0, weight=1)
        table_frame.columnconfigure(0, weight=1)
        self.result_tree = ttk.Treeview(table_frame, show="headings", selectmode="browse")
        self.result_tree.tag_configure("alternate", background=ALTERNATE)
        self.heading_font = tkfont.Font(root=self.root, font=ttk.Style(page).lookup("Treeview.Heading", "font"))
        y_scroll = ttk.Scrollbar(table_frame, orient=tk.VERTICAL, command=self.result_tree.yview)
        x_scroll = ttk.Scrollbar(table_frame, orient=tk.HORIZONTAL, command=self.result_tree.xview)
        self.result_tree.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)
        self.result_tree.grid(row=0, column=0, sticky="nsew")
        y_scroll.grid(row=0, column=1, sticky="ns")
        x_scroll.grid(row=1, column=0, sticky="ew")
        self.result_tree.bind("<<TreeviewSelect>>", self._on_result_select)
        self.empty_panel = ttk.Frame(table_frame, style="Panel.TFrame", padding=px(12))
        self.empty_title = ttk.Label(self.empty_panel, text="No annotations loaded", style="Section.TLabel", background=PANEL)
        self.empty_title.pack(pady=(0, 8))
        self.empty_hint = ttk.Label(self.empty_panel, text="Run an analysis or open a results workbook.",
                                    style="Muted.Panel.TLabel", wraplength=px(400), justify=tk.CENTER)
        self.empty_hint.pack()
        self.empty_panel.place(relx=0.5, rely=0.45, anchor="center")

        sidebar.columnconfigure(0, weight=1)
        sidebar.rowconfigure(0, weight=3)
        sidebar.rowconfigure(1, weight=2)
        self.detail_text = self._text_panel(sidebar, "Selected annotation", row=0, height=6)
        self.detail_text.tag_configure("field", font=self.heading_font, foreground=MUTED)
        self.log_text = self._text_panel(sidebar, "Run log", row=1, height=4)
        self.log_text.tag_configure("warning", foreground=WARNING)
        self._set_detail("Select a row to inspect its annotation.")

    def _text_panel(self, parent: ttk.Frame, title: str, row: int, height: int) -> tk.Text:
        px = self.px
        panel = ttk.Frame(parent, style="Panel.TFrame", padding=(px(12), px(9), px(6), px(8)))
        panel.grid(row=row, column=0, sticky="nsew", pady=(0 if row == 0 else px(10), 0))
        heading = ttk.Frame(panel, style="Panel.TFrame")
        heading.pack(fill=tk.X, pady=(0, px(6)))
        ttk.Label(heading, text=title, style="Section.Panel.TLabel").pack(side=tk.LEFT)
        if row == 0:
            ttk.Checkbutton(heading, text="All fields", style="Panel.TCheckbutton", variable=self.show_all_fields,
                            command=self._on_result_select).pack(side=tk.RIGHT, padx=(0, px(5)))
        text = tk.Text(panel, width=18, height=height, bg=PANEL, fg=INK, relief=tk.FLAT,
                       highlightthickness=0, borderwidth=0, padx=0, pady=px(2),
                       spacing2=px(2), spacing3=px(6), selectbackground=SELECTION, selectforeground=INK,
                       wrap=tk.WORD, font=UI_FONT, state=tk.DISABLED)
        scroll = ttk.Scrollbar(panel, orient=tk.VERTICAL, command=text.yview)
        text.configure(yscrollcommand=scroll.set)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        text.pack(fill=tk.BOTH, expand=True)
        return text

    def show_login(self) -> None:
        """Compatibility entry point; setup is the initial page."""
        self.show_setup()

    def show_setup(self) -> None:
        self.notebook.select(self.setup_page)

    def show_results(self) -> None:
        self.notebook.select(self.results_page)

    def _choose_mzml(self) -> None:
        if self.running:
            return
        paths = filedialog.askopenfilenames(parent=self.root, title="Select mzML files",
                                           filetypes=[("mzML files", "*.mzML *.mzml")])
        if paths:
            self.selection.mzml_files = tuple(Path(path) for path in paths)
            self._refresh_selection_labels()

    def _choose_output_file(self) -> None:
        if self.running:
            return
        path = filedialog.asksaveasfilename(parent=self.root, title="Set output workbook",
            filetypes=[("Excel workbooks", "*.xlsx")], defaultextension=".xlsx",
            initialfile="SphinGOlipID_results.xlsx")
        if path:
            self.selection.output_file = Path(path)
            self._refresh_selection_labels()

    def _choose_result_file(self) -> None:
        if self.running:
            return
        path = filedialog.askopenfilename(parent=self.root, title="Open MS/MS results",
                                          filetypes=[("Excel workbooks", "*.xlsx")])
        if path and self._load_result_table(Path(path)):
            self.show_results()
            self.run_status.set(self.result_notice or "Workbook open. Search, filter or click a column heading to sort.")

    def _refresh_selection_labels(self) -> None:
        paths = self.selection.mzml_files
        self.path_vars["mzml_files"].set(str(paths[0]) if len(paths) == 1 else
            f"{len(paths)} selected: " + "; ".join(path.name for path in paths) if paths else "Not selected")
        self.path_vars["output_file"].set(str(self.selection.output_file) if self.selection.output_file else "Not selected")
        count = int(bool(paths)) + int(self.selection.output_file is not None)
        targeted = self.workflow_mode.get() == TARGETED_MODE
        selected = self.selection.target_lists
        self.path_vars["target_lists"].set("; ".join(p.name for p in selected) or "Not selected")
        total = 3 if targeted else 2
        count += int(targeted and bool(selected))
        self.setup_status.set(f"{count} of {total} inputs selected" if count < total else f"Ready · {len(paths)} mzML selected")
        self.run_button.configure(state=tk.NORMAL if count == total and not self.running else tk.DISABLED)

    def _change_unit(self, key):
        unit = self.units[key].get()
        previous = self._previous_units[key]
        if unit not in self._unit_values[key] or unit == previous:
            return
        self._unit_values[key][previous] = self.parameter_vars[key].get()
        self._previous_units[key] = unit
        self.parameter_vars[key].set(self._unit_values[key][unit])
        spinner = self.fragment_spinner if key == "fragment_ppm" else self.precursor_spinner
        spinner.configure(from_=0.0001 if unit == "Da" else 0.1, to=10 if unit == "Da" else 1000,
                          increment=(0.001 if key == "precursor_ppm" else 0.01) if unit == "Da" else 1)

    def _reset_parameters(self) -> None:
        if self.running:
            return
        for unit in self.units.values():
            unit.set("ppm")
        for key, variable in self.parameter_vars.items():
            variable.set(str(UntargetedConfig.__dataclass_fields__[key].default))
        self.save_intermediate.set(False)
        self.target_rt_tolerance.set("0.50")
        self.merge_duplicates.set(True)
        self.acidic_weights = {}
        self._unit_values = {k: v.copy() for k, v in TOLERANCE_DEFAULTS.items()}
        self.xcms_options = {}
        self.polarity_var.set("Positive")

    def _validate_selection(self) -> str | None:
        missing = []
        if not self.selection.mzml_files:
            missing.append("mzML files")
        if self.selection.output_file is None:
            missing.append("output workbook")
        if self.workflow_mode.get() == TARGETED_MODE and not self.selection.target_lists:
            missing.append("Target lists")
        if missing:
            return "Select the following: " + ", ".join(missing)
        for path in self.selection.mzml_files:
            if not path.is_file() or path.suffix.lower() != ".mzml":
                return f"Invalid or missing mzML file: {path}"
        if self.selection.output_file.exists() and not self.selection.output_file.is_file():
            return "Choose an .xlsx file for the output workbook."
        return None

    def _build_config(self) -> UntargetedConfig | TargetedListConfig:
        error = self._validate_selection()
        if error:
            raise ValueError(error)
        targeted = self.workflow_mode.get() == TARGETED_MODE
        parameters = parse_matching_parameters({key: var.get() for key, var in self.parameter_vars.items()}, targeted=targeted)
        for key, variable in self.units.items():
            if variable.get() == "Da":
                parameters[key.replace("_ppm", "_da")] = parameters[key]
                parameters[key] = None
            elif variable.get() != "ppm":
                raise ValueError("Choose ppm or Da for each mass tolerance.")
        modes = {"Positive": "+", "Negative": "-"}
        if self.polarity_var.get() not in modes:
            raise ValueError("Choose positive or negative polarity.")
        if targeted:
            return TargetedListConfig(self.selection.mzml_files, self.selection.output_file, self.selection.target_lists,
                polarity=modes[self.polarity_var.get()], rt_tolerance_min=float(self.target_rt_tolerance.get()),
                merge_duplicates=self.merge_duplicates.get(), acidic_weights=dict(self.acidic_weights), **parameters)
        return UntargetedConfig(
            mzml_files=self.selection.mzml_files,
            output_file=self.selection.output_file,
            polarity=modes[self.polarity_var.get()],
            save_intermediate=self.save_intermediate.get(),
            acidic_weights=dict(self.acidic_weights),
            **parameters, **self.xcms_options,
        )

    def _edit_xcms(self) -> None:
        from .xcms_dialog import XcmsSettingsDialog

        def number(key):
            # The user may open the dialog while a main field is being edited.
            try:
                value = float(self.parameter_vars[key].get())
                if math.isfinite(value) and (value > 0 or (key == "noise" and value == 0)):
                    return value
            except ValueError:
                pass
            return UntargetedConfig.__dataclass_fields__[key].default

        ppm = number("precursor_ppm") if self.precursor_unit.get() == "ppm" else None
        automatic = automatic_xcms_values(ppm, number("noise"))

        def save(options):
            self.xcms_options = options

        XcmsSettingsDialog(self.root, self.xcms_options, automatic, save)

    def _edit_acidic_weights(self) -> None:
        from .acidic_scoring import SCORING_PROFILES, normalize_acidic_weights

        dialog = tk.Toplevel(self.setup_page)
        dialog.title('Scoring Weights')
        dialog.transient(self.setup_page.winfo_toplevel())
        px = self.px
        panel = ttk.Frame(dialog, padding=px(16))
        panel.pack(fill=tk.BOTH, expand=True)
        ttk.Label(panel, text='Scoring Weights', style='Section.TLabel').pack(anchor='w', pady=(0, px(4)))
        ttk.Label(panel, text='Set relative weights for positive-ion scoring pools. Weights are normalized to 100%.').pack(anchor='w')
        ttk.Label(panel, text='Defaults: 60 / 20 / 20 for three pools and 60 / 40 for two. Diagnostic gates apply separately.',
                  style="Muted.TLabel").pack(anchor='w', pady=(px(3), px(10)))
        profiles = dict(self.acidic_weights)
        lipid = tk.StringVar(value='GM3')
        display = {'LSM': 'Lyso-SM', 'SM': 'SM [M+H]+', 'Cer1P': 'Cer1P [M+H]+'}
        profile_keys = {display.get(key, key): key for key in SCORING_PROFILES}
        selection = ttk.Combobox(panel, textvariable=lipid, values=tuple(sorted(profile_keys)), state='readonly', width=27)
        selection.pack(anchor='w')
        fields = ttk.Frame(panel)
        fields.pack(fill=tk.X, pady=px(12))
        labels = {'hg': 'HG', 'lcb': 'LCB', 'fah': 'FAH', 'other': 'Other'}
        values = []
        shown = 'GM3'
        error = tk.StringVar()
        ttk.Label(panel, textvariable=error, style="Warning.TLabel").pack(anchor='w')

        def render():
            for widget in fields.winfo_children():
                widget.destroy()
            values.clear()
            pools, defaults = SCORING_PROFILES[shown]
            for column, (pool, value) in enumerate(zip(pools, profiles.get(shown, defaults))):
                ttk.Label(fields, text=labels[pool]).grid(row=0, column=column, sticky='w', padx=(0, px(12)))
                var = tk.StringVar(value=f'{value:.12g}')
                ttk.Entry(fields, textvariable=var, width=10).grid(row=1, column=column, padx=(0, px(12)))
                values.append(var)

        def store():
            try:
                normalized = normalize_acidic_weights({shown: tuple(var.get() for var in values)})
            except ValueError:
                error.set('Enter finite, nonnegative weights with at least one positive value.')
                return False
            profiles.pop(shown, None)
            profiles.update(normalized)
            error.set('')
            return True

        def switch(_event):
            nonlocal shown
            if store():
                shown = profile_keys[lipid.get()]
                render()
            else:
                lipid.set(display.get(shown, shown))

        def reset_profile():
            profiles.pop(shown, None)
            error.set('')
            render()

        def save():
            if store():
                self.acidic_weights = profiles
                dialog.destroy()

        selection.bind('<<ComboboxSelected>>', switch)
        buttons = ttk.Frame(panel)
        buttons.pack(fill=tk.X)
        ttk.Button(buttons, text='Reset This Class', command=reset_profile).pack(side=tk.LEFT)
        ttk.Button(buttons, text='Apply', command=save, style="Primary.TButton").pack(side=tk.RIGHT)
        ttk.Button(buttons, text='Cancel', command=dialog.destroy).pack(side=tk.RIGHT, padx=px(8))
        render()
        dialog.grab_set()

    def _begin_run(self, stage: str, *, exporting: bool = False) -> None:
        # Finalize closed Tk/Matplotlib dialog cycles on the UI thread before
        # a workbook worker can trigger garbage collection in the background.
        gc.collect()
        self.running = True
        self.exporting_annotations = exporting
        self.run_started = monotonic()
        self.run_stage = stage
        self.run_status.set(stage)
        self._set_running_ui()
        self.progress.pack(side=tk.RIGHT, padx=(self.px(16), 0))
        self.progress.configure(mode="indeterminate")
        self.progress.start(12)

    def _start_run(self) -> None:
        if self.running:
            return
        try:
            config = self._build_config()
        except ValueError as exc:
            messagebox.showwarning("Check inputs and parameters", str(exc), parent=self.root)
            return
        self._begin_run("Preparing analysis")
        self._replace_text(self.log_text, "")
        if self.current_result is None:
            self.result_path.set("Generating MS/MS results…")
            self.empty_title.configure(text="Matching MS/MS spectra")
            self.empty_hint.configure(text="Results will appear when the analysis finishes.\nProgress is shown at the bottom of the window.")
        else:
            self.result_path.set(f"Analysis in progress · Previous workbook: {self.current_result.name}")
        self.show_results()
        self._append_log("Analysis started.")
        try:
            threading.Thread(target=self._run_backend, args=(config,), daemon=True).start()
        except Exception as exc:
            self.ui_queue.put(("error", f"Could not start analysis: {exc}"))

    def _run_backend(self, config: UntargetedConfig | TargetedListConfig) -> None:
        """Use a frozen config snapshot; the worker never reads Tk variables."""
        logger = logging.getLogger(f"sphingolipid_toolkit.gui.{id(self)}")
        logger.setLevel(logging.INFO)
        logger.propagate = False
        handler = QueueLogHandler(self.ui_queue)
        logger.addHandler(handler)
        try:
            run = run_targeted_list if isinstance(config, TargetedListConfig) else run_untargeted
            result = run(config, logger=logger)
            self.ui_queue.put(("done", Path(result)))
        except Exception as exc:
            self.ui_queue.put(("error", str(exc)))
        finally:
            logger.removeHandler(handler)
            handler.close()

    def _set_running_ui(self) -> None:
        state = tk.DISABLED if self.running else tk.NORMAL
        for widget in self.input_controls:
            widget.configure(state="readonly" if not self.running and isinstance(widget, ttk.Combobox) else state)
        self.setup_open_button.configure(state=state)
        self.results_open_button.configure(state=state)
        self.export_button.configure(state=tk.NORMAL if self.current_result and not self.running else tk.DISABLED)
        can_report = self.current_result and self.result_has_annotation_report and not self.running
        self.ecn_button.configure(state=tk.NORMAL if can_report else tk.DISABLED)
        can_export = can_report and self.result_sheet in ("annotations", "spectrum_matches")
        self.annotations_button.configure(state=tk.NORMAL if can_export else tk.DISABLED)
        self.result_sheet_picker.configure(state="readonly" if self.current_result and not self.running else tk.DISABLED)
        self.all_sheets_button.configure(state=tk.NORMAL if self.current_result and not self.running
                                         and set(SUPPORT_SHEETS).intersection(self.workbook_sheets) else tk.DISABLED)
        self.score_filter_entry.configure(state=tk.NORMAL if any(col in self.result_df for col in SCORE_COLUMNS) else tk.DISABLED)
        self.run_button.configure(text="Running…" if self.running and not self.exporting_annotations else "Run Analysis")
        self._refresh_selection_labels()

    def _finish_run(self) -> None:
        self.running = self.exporting_annotations = False
        self.progress.stop()
        self.progress.pack_forget()
        self.progress.configure(mode="determinate", value=0)
        self._set_running_ui()

    def _drain_queue(self) -> None:
        if self.closed:
            return
        try:
            for _ in range(100):
                kind, payload = self.ui_queue.get_nowait()
                if kind == "log":
                    line, message = payload
                    self._append_log(line)
                    for prefix, stage in STAGES:
                        if message.startswith(prefix):
                            self.run_stage = stage
                            break
                elif kind in ("annotations_saved", "annotations_error"):
                    self._finish_run()
                    if kind == "annotations_saved":
                        self.run_status.set(payload)
                        self._append_log(payload)
                    else:
                        self.run_status.set("Annotation export failed. The current results are still open.")
                        messagebox.showerror("Could not export annotations", str(payload), parent=self.root)
                elif kind == "done":
                    self._finish_run()
                    self._append_log(f"Analysis complete: {payload}")
                    elapsed = int(monotonic() - self.run_started)
                    if self._load_result_table(Path(payload)):
                        count = len(self.result_df)
                        self.run_status.set(self.result_notice or
                                            f"Analysis complete · {count} {'candidate' if count == 1 else 'candidates'} · {elapsed} s")
                    else:
                        self.run_status.set("Analysis finished. The results workbook could not be opened.")
                        if self.current_result and Path(payload).resolve() == self.current_result.resolve():
                            # This path now refers to the new export, so the old
                            # preview can no longer serve as its Save As source.
                            self.current_result = self.result_sheet = None
                            self.result_has_annotation_report = False
                            self.result_stamp = None
                            self.result_sheet_var.set("")
                            self.result_sheet_picker.configure(values=())
                            self.result_df = pd.DataFrame()
                            self.result_columns = []
                            self._reset_filters()
                            self._set_running_ui()
                        self._show_run_error("Could not load workbook", "Choose Open Results to try again.")
                elif kind == "error":
                    self._finish_run()
                    self._append_log(f"Analysis failed: {payload}")
                    self.run_status.set("Analysis failed. Check the run log and input settings.")
                    self._show_run_error("Analysis failed", "Check the run log and return to Analysis Setup to adjust the settings.")
                    messagebox.showerror("Analysis failed", str(payload), parent=self.root)
        except queue.Empty:
            pass
        finally:
            if not self.closed:
                if self.running:
                    seconds = int(monotonic() - self.run_started)
                    self.run_status.set(f"Running · {self.run_stage} · Elapsed {seconds // 60:02d}:{seconds % 60:02d}")
                self.queue_after = self.root.after(120, self._drain_queue)

    def _show_run_error(self, title: str, hint: str) -> None:
        if self.current_result is not None:
            self.result_path.set(f"{title} · Previous workbook: {self.current_result.name}")
        else:
            self.result_path.set(title)
            self.empty_title.configure(text=title)
            self.empty_hint.configure(text=hint)

    def _append_log(self, text: str) -> None:
        self.log_text.configure(state=tk.NORMAL)
        is_warning = text.startswith("Analysis failed: ") or any(f" {level} " in text for level in ("WARNING", "ERROR", "CRITICAL"))
        self.log_text.insert(tk.END, text + "\n", ("warning",) if is_warning else ())
        self.log_text.see(tk.END)
        self.log_text.configure(state=tk.DISABLED)

    def _load_result_table(self, path: Path, sheet: str | None = None) -> bool:
        try:
            stamp = workbook_stamp(path)
            with pd.ExcelFile(path, engine="openpyxl") as workbook:
                sheets = workbook.sheet_names
                multiple = "input_files" in sheets and (workbook.book["input_files"].max_row or 0) > 2
                if sheet is None:
                    sheet = "annotations" if "annotations" in sheets else sheets[0]
                    if sheet == "annotations" and "spectrum_matches" in sheets:
                        if (multiple or workbook.book[sheet].max_row == 1) and (workbook.book["spectrum_matches"].max_row or 0) > 1:
                            sheet = "spectrum_matches"
                unlinked_count = 0
                notice = ""
                if "parameters" in sheets and "spectrum_matches" in sheets:
                    for pair in workbook.book["parameters"].iter_rows(min_col=1, max_col=2, values_only=True):
                        if pair[0] == "unlinked_identified_ms2_count" and isinstance(pair[1], int):
                            unlinked_count = pair[1]
                        if pair[0] == "xcms_unavailable" and pair[1]:
                            notice = "XCMS unavailable · MS/MS only for affected files · No peak areas"
                if sheet == "parameters":
                    # The mixed value column needs the original Excel types, including booleans.
                    rows = workbook.book[sheet].values
                    headers = next(rows, ())
                    frame = pd.DataFrame(rows, columns=headers, dtype=object)
                else:
                    frame = pd.read_excel(workbook, sheet_name=sheet, dtype=SCAN_ID_DTYPES, keep_default_na=False, na_values=[""])
            if workbook_stamp(path) != stamp:
                raise ValueError("The workbook changed while loading. Open it again.")
            frame.columns = frame.columns.map(str)
            normalize_result_names(frame)
            annotations = sheet in {"annotations", "spectrum_matches"} or any(col in frame for col in NAME_COLUMNS)
            if annotations:
                frame = add_standard_score_columns(frame)
            score = next((column for column in SCORE_COLUMNS if column in frame), None)
            if score is not None and score != "total_score":
                # A view alias only. The workbook retains the original values.
                factor = 100 if score in FRACTIONAL_SCORE_COLUMNS else 1
                frame["total_score"] = pd.to_numeric(frame[score], errors="coerce") * factor
        except Exception as exc:
            messagebox.showerror("Could not open workbook", str(exc), parent=self.root)
            return False
        self.result_df = frame.reset_index(drop=True)
        self.result_notice = notice
        if path != self.current_result:
            self.show_all_sheets.set(False)
            self.show_all_fields.set(False)
        self.current_result = path
        self.result_stamp = stamp
        self.result_has_annotation_report = 'input_files' in sheets and any(
            name in sheets for name in ('annotations', 'spectrum_matches'))
        self.result_sheet = sheet
        self.workbook_sheets = sheets
        self.result_sheet_var.set(sheet)
        if sheet in SUPPORT_SHEETS:
            self.show_all_sheets.set(True)
        self._update_sheet_choices()
        self.result_path.set(str(path))
        self.result_columns = []
        self.column_titles = {}
        self.column_widths = {}
        for aliases, title, width in RESULT_FIELDS:
            column = next((col for col in aliases if col in frame.columns), None)
            if column == "possible_isotope" and frame[column].isna().all():
                continue
            if column is not None:
                if column in {"signal_intensity", "Abund"}:
                    title = "Signal intensity"
                if column in {"observed_rt", "RT"} and "rt_minutes" not in frame:
                    title = "Retention time (min)"
                self.result_columns.append(column)
                self.column_titles[column] = title
                self.column_widths[column] = width
        if sheet == "spectrum_matches":
            # Every spectrum has an acquisition time, including hits without a peak apex.
            for column, title, width in (("native_scan_id", "MS2 scan", 104), ("association_status", "Peak link", 152)):
                if column in frame:
                    self.result_columns.insert(5, column)
                    self.column_titles[column] = title
                    self.column_widths[column] = width
            if "observed_rt" in self.result_columns:
                self.result_columns.remove("observed_rt")
                self.result_columns.insert(3, "observed_rt")
                self.column_titles["observed_rt"] = "MS2 RT (min)"
                self.column_widths["observed_rt"] = 112
                if "apex_rt_min" in self.result_columns:
                    self.result_columns.remove("apex_rt_min")
                    self.result_columns.append("apex_rt_min")
        if not annotations or not self.result_columns:
            for column in frame.columns:
                if column not in self.column_titles:
                    self.result_columns.append(column)
                    self.column_titles[column] = LEGACY_HEADINGS.get(column, column)
                    self.column_widths[column] = 140
        self._reset_filters()
        self._set_running_ui()
        row_unit = "row" if len(frame) == 1 else "rows"
        hint = "Select a row to inspect its details."
        if sheet == "identification_table" and not self.result_has_annotation_report:
            hint = "Open the original results workbook to review spectra or run ECN."
        if sheet == "annotations" and unlinked_count:
            hint = f"Unlinked MS/MS scans with hits: {unlinked_count}. See spectrum_matches."
        if notice:
            hint = notice + ". See parameters for details."
        self._set_detail(f"{sheet} · {len(frame)} {row_unit}\n\n{hint}")
        return True

    def _update_sheet_choices(self):
        sheets = self.workbook_sheets
        if not self.show_all_sheets.get() and "annotations" in sheets:
            sheets = [name for name in PRIMARY_SHEETS if name in self.workbook_sheets] + [
                name for name in self.workbook_sheets if name not in PRIMARY_SHEETS and name not in SUPPORT_SHEETS
            ]
        self.result_sheet_picker.configure(values=sheets)
        if self.result_sheet not in sheets and sheets:
            self.result_sheet_var.set("annotations" if "annotations" in sheets else sheets[0])
            self._change_result_sheet()

    def _change_result_sheet(self, _event: tk.Event | None = None) -> None:
        sheet = self.result_sheet_var.get()
        if self.current_result and sheet != self.result_sheet:
            if not self._load_result_table(self.current_result, sheet=sheet):
                self.result_sheet_var.set(self.result_sheet or "")

    def _schedule_filter(self, *_args: Any) -> None:
        if self.filter_after is not None:
            self.root.after_cancel(self.filter_after)
        self.filter_after = self.root.after(220, self._apply_filters)

    def _reset_filters(self) -> None:
        self.search_var.set("")
        self.score_filter_var.set("")
        self.sort_column = None
        self.sort_descending = False
        self._apply_filters()

    def _sort_results(self, column: str) -> None:
        self.sort_descending = not self.sort_descending if self.sort_column == column else False
        self.sort_column = column
        self._apply_filters()

    def _apply_filters(self) -> None:
        if self.filter_after is not None:
            self.root.after_cancel(self.filter_after)
            self.filter_after = None
        try:
            text = self.score_filter_var.get().strip()
            try:
                minimum = float(text) if text else None
            except ValueError as exc:
                raise ValueError("Enter a valid minimum score or leave it blank to show all scores.") from exc
            if minimum is not None and (not math.isfinite(minimum) or not 0 <= minimum <= 100):
                raise ValueError("Enter a score between 0 and 100 or leave it blank to show all scores.")
            view = filter_result_rows(self.result_df, self.search_var.get(), minimum,
                                      self.sort_column, self.sort_descending)
        except ValueError as exc:
            self.filter_message.set(str(exc))
            return
        self.filter_message.set("")
        self.filtered_results = view
        self.result_page = 0
        self._render_result_page()

    def _change_result_page(self, offset: int) -> None:
        self.result_page += offset
        self._render_result_page()

    def _render_result_page(self) -> None:
        view = self.filtered_results
        pages = max(1, math.ceil(len(view) / RESULT_PAGE_SIZE))
        self.result_page = max(0, min(self.result_page, pages - 1))
        start = self.result_page * RESULT_PAGE_SIZE
        visible = view.iloc[start:start + RESULT_PAGE_SIZE]
        self.result_page_label.set(f"{self.result_page + 1} / {pages} pages" if pages > 1 else "")
        self.previous_result_page.state(["!disabled"] if self.result_page else ["disabled"])
        self.next_result_page.state(["!disabled"] if self.result_page + 1 < pages else ["disabled"])
        self.peak_button.state(["disabled"])
        self.result_tree.delete(*self.result_tree.get_children())
        self.result_tree.configure(columns=self.result_columns)
        for col in self.result_columns:
            suffix = (" ▼" if self.sort_descending else " ▲") if col == self.sort_column else ""
            anchor = tk.E if col in NUMERIC_RESULT_COLUMNS else tk.W
            self.result_tree.heading(col, text=self.column_titles[col] + suffix, anchor=anchor,
                                     command=lambda column=col: self._sort_results(column))
            label_width = self.heading_font.measure(self.column_titles[col] + suffix) + self.px(20)
            minimum = self.px(200 if col in NAME_COLUMNS else 75)
            self.result_tree.column(col, width=max(label_width, self.px(self.column_widths[col])), anchor=anchor,
                                    minwidth=minimum,
                                    stretch=col == self.result_columns[0])
        for display_index, row in enumerate(visible[self.result_columns].itertuples(name=None)):
            idx, *values = row
            self.result_tree.insert("", tk.END, iid=str(idx),
                                    values=[self._format_table_cell(col, value) for col, value in zip(self.result_columns, values)],
                                    tags=("alternate",) if display_index % 2 else ())
        self.result_tree.yview_moveto(0)
        unit = "row" if len(self.result_df) == 1 else "rows"
        self.result_summary.set(f"Showing {len(view)} of {len(self.result_df)} {unit}")
        if view.empty:
            if self.current_result:
                self.empty_title.configure(text="No records in this worksheet" if self.result_df.empty else "No matching records")
                hint = "Change the search or score threshold, or reset the filters."
                if self.result_df.empty:
                    hint = ("Check spectrum_matches for MS/MS hits without an associated peak."
                            if self.result_sheet == "annotations" else "Select another worksheet.")
                self.empty_hint.configure(text=hint)
            self.empty_panel.place(relx=0.5, rely=0.45, anchor="center")
        else:
            self.empty_panel.place_forget()
        self._set_detail("Select a row to inspect its details.")

    def _on_result_select(self, _event: tk.Event | None = None) -> None:
        selected = self.result_tree.selection()
        if not selected:
            self.peak_button.state(["disabled"])
            return
        row = self.result_df.loc[int(selected[0])]
        from .peak_review import can_review_peak
        available = can_review_peak(row)
        self.peak_button.state(["!disabled"] if available else ["disabled"])
        if self.show_all_fields.get():
            columns = dict.fromkeys([*self.result_columns, *row.index])
            lines = [f"{self.column_titles.get(col, LEGACY_HEADINGS.get(col, col))}: {self._format_cell(row[col], limit=2000)}"
                     for col in columns]
        elif any(key in row for key in NAME_COLUMNS):
            lines = []
            for aliases, title in (
                (NAME_COLUMNS, "Lipid name"), (("adduct",), "Adduct"),
                (("observed_mz", "precursor_mz", "target"), "Precursor m/z"),
                (("apex_rt_min",), "Apex RT (min)"), (("total_score",), "MS/MS score"),
                (("matched_fragment_count",), "Matched ions"), (("peak_area",), "Peak area"),
                (("observed_rt", "rt_minutes", "RT"), "MS2 RT (min)"),
                (("native_scan_id", "scan_id"), "MS2 scan"), (("association_status",), "Peak link"),
                (("possible_isf",), "Possible parent ion"),
                (("possible_isotope",), "Suspected isotope"),
            ):
                col = next((key for key in aliases if key in row and self._format_cell(row[key])), None)
                if col is None:
                    continue
                if title == "MS2 RT (min)" and self.result_sheet != "spectrum_matches" and pd.notna(row.get("apex_rt_min")):
                    continue
                if col == "association_status" and row[col] == "linked" and self.result_sheet == "annotations":
                    continue
                value = self._format_table_cell(col, row[col])
                if col == "peak_area" and pd.api.types.is_number(row[col]):
                    value = f"{row[col]:,.2f}"
                lines.append(f"{title}: {value}")
        else:
            lines = [f"{self.column_titles[col]}: {self._format_table_cell(col, row[col])}"
                     for col in self.result_columns if self._format_cell(row[col])][:10]
        self._set_detail("\n".join(lines))
        line_number = 1
        for line in lines:
            self.detail_text.tag_add("field", f"{line_number}.0", f"{line_number}.{line.find(': ') + 1}")
            line_number += 1 + line.count("\n")
        self.detail_text.yview_moveto(0)

    def _open_peak_review(self) -> None:
        from .peak_review import open_peak_review

        selected = self.result_tree.selection()
        if not selected or self.peak_button.instate(["disabled"]):
            return
        row = self.result_df.loc[int(selected[0])]
        source = Path(row["source_path"])
        if not source.is_file():
            nearby = self.current_result.parent / source.name
            if nearby.is_file():
                source = nearby
            else:
                chosen = filedialog.askopenfilename(parent=self.root, title=f"Locate source file: {source.name}",
                                                    filetypes=[("mzML", "*.mzML *.mzml")])
                if not chosen:
                    return
                source = Path(chosen)
        directory = self.current_result.parent if self.current_result else None
        open_peak_review(self.root, row, source, evidence_dir=directory)

    @staticmethod
    def _replace_text(widget: tk.Text, text: str) -> None:
        widget.configure(state=tk.NORMAL)
        widget.delete("1.0", tk.END)
        widget.insert(tk.END, text)
        widget.configure(state=tk.DISABLED)

    def _set_detail(self, text: str) -> None:
        self._replace_text(self.detail_text, text)

    def _export_annotations(self) -> None:
        from .annotation_report import annotation_export_name, export_annotations, load_annotation_source

        workbook, sheet, stamp = self.current_result, self.result_sheet, self.result_stamp
        if (self.running or not workbook or not self.result_has_annotation_report
                or sheet not in ("annotations", "spectrum_matches")):
            return
        name = filedialog.asksaveasfilename(
            parent=self.root, title=f"Export Annotations · {sheet}",
            filetypes=[("Excel workbooks", "*.xlsx")], defaultextension=".xlsx",
            initialdir=workbook.parent, initialfile=annotation_export_name(workbook, sheet))
        if not name:
            return

        def write_table():
            try:
                source = load_annotation_source(workbook, sheet=sheet)
                if source.stamp != stamp:
                    raise ValueError("The workbook changed. Reopen it before exporting annotations.")
                # The results view exports all scans. Consolidation belongs to Review & Export.
                details = []
                saved = export_annotations(source, Path(name), merge_repeats=False if source.by_spectrum else None,
                                           on_gap=details.append)
                message = (f"Exported {sheet} · {saved.name}" if len(source.samples) > 1 and not source.by_spectrum else
                           f"Exported {len(source.annotations)} rows from {sheet} · {saved.name}")
                self.ui_queue.put(("annotations_saved", " ".join([message, *details])))
            except Exception as exc:
                self.ui_queue.put(("annotations_error", str(exc)))

        self._begin_run(f"Exporting all rows from {sheet}", exporting=True)
        try:
            threading.Thread(target=write_table, daemon=False).start()
        except Exception as exc:
            self.ui_queue.put(("annotations_error", str(exc)))

    def _open_ecn_report(self) -> None:
        from .ecn_dialog import AnnotationReviewDialog

        if self.current_result and self.result_has_annotation_report and not self.running:
            sheet = 'spectrum_matches' if self.result_sheet == 'spectrum_matches' else 'annotations'
            AnnotationReviewDialog(self.root, self.current_result, sheet=sheet, sheets=self.workbook_sheets)

    def _save_current_result_as(self) -> None:
        if self.running or not self.current_result:
            return
        path = filedialog.asksaveasfilename(parent=self.root, title="Save complete results workbook",
                                            filetypes=[("Excel workbooks", "*.xlsx")],
                                            defaultextension=".xlsx", initialfile=self.current_result.name)
        if not path:
            return
        try:
            copy_identification_bundle(self.current_result, Path(path))
            self.run_status.set(f"Saved results to {path}")
        except Exception as exc:
            messagebox.showerror("Could not save results", str(exc), parent=self.root)

    def _format_table_cell(self, column: str, value: Any) -> str:
        if column == "association_status":
            return ASSOCIATION_LABELS.get(value, self._format_cell(value))
        if column in TABLE_DECIMALS and pd.api.types.is_number(value) and pd.notna(value):
            return f"{value:.{TABLE_DECIMALS[column]}f}"
        return self._format_cell(value)

    @staticmethod
    def _format_cell(value: Any, limit: int = 120) -> str:
        if value is None:
            return ""
        if not isinstance(value, (list, tuple, dict)):
            try:
                if pd.isna(value):
                    return ""
            except (TypeError, ValueError):
                pass
        text = str(value)
        return text if len(text) <= limit else text[:limit - 3] + "..."

    def _on_close(self) -> None:
        if self.closed:
            return
        if self.exporting_annotations:
            messagebox.showwarning("Export in progress", "Wait for the workbook to finish saving.", parent=self.root)
            return
        if self.running:
            messagebox.showwarning("Analysis in progress", "Wait for the analysis to finish before closing the window.", parent=self.root)
            return
        self.closed = True
        self.root.after_cancel(self.queue_after)
        if self.filter_after is not None:
            self.root.after_cancel(self.filter_after)
        self.root.destroy()


def main() -> int:
    enable_windows_dpi()
    root = tk.Tk()
    SphinGOlipIDApp(root)
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
