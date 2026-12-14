"""Tk review of an exported workbook, with optional ECN and sample areas."""
from __future__ import annotations

import gc
from pathlib import Path
from time import monotonic
from queue import Empty, Queue
from threading import Thread
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np
import pandas as pd

from .annotation_report import (DEFAULT_ECN_WINDOW_MIN, STATUS_NAMES, annotation_export_name,
                                annotation_selection, assess_ecn, export_annotation_report, export_annotations,
                                initial_review, load_annotation_source, refit_coelution)
from .gui_theme import (ACCENT, ALTERNATE, BACKGROUND, INK, MUTED, PANEL, SELECTION,
                        WARNING, display_scale, size_window, style_review_axis)
from .rt_iup import predict_values


PAGE_SIZE = 200
ISF_COLOR = '#885582'
RT_SOURCES = {'annotations': 'Peak apex', 'spectrum_matches': 'MS/MS acquisition'}
TABLE_FIELDS = (
    ('sample_id', 'Sample', 59), ('lipid_name', 'Lipid name', 132), ('ecn_rt_min', 'ECN RT', 62),
    ('predicted_rt_min', 'Fit RT', 56), ('delta_rt_min', 'ΔRT', 54), ('total_score', 'Score', 52),
    ('ecn_status', 'Status', 107), ('selected', 'Keep', 45),
)


class AnnotationReviewDialog:
    def __init__(self, parent: tk.Misc, workbook: Path, *, sheet: str = 'annotations', sheets=None):
        self.workbook = workbook
        self.sources = [key for key in RT_SOURCES if sheets is None or key in sheets]
        self.window = tk.Toplevel(parent)
        self.window.title('SphinGOlipID · ECN Review & Export')
        self.window.configure(background=BACKGROUND)
        self.window.transient(parent)
        size_window(self.window, 1300, 730, 860, 500)
        self.window.protocol('WM_DELETE_WINDOW', self._close)
        self.window.bind('<Destroy>', self._cancel_poll)
        self.window.grab_set()
        self.review = None
        self.timer = None
        self.busy = False
        self.saving = False
        self.page = 0
        self.visible = pd.DataFrame()
        self.rt = tk.StringVar(self.window, value=f'{DEFAULT_ECN_WINDOW_MIN:.2f}')
        self.merge = tk.BooleanVar(self.window, value=False)
        self.exclude_isf = tk.BooleanVar(self.window, value=False)
        self.feedback = tk.StringVar(self.window)
        self.status = tk.StringVar(self.window)
        self.page_label = tk.StringVar(self.window)
        self.selected = pd.Series(dtype=bool)
        self._build(workbook)
        self.source_picker.current(self.sources.index(sheet) if sheet in self.sources else 0)
        self.rt.trace_add('write', self._clear_review)
        self._load_source()

    def _load_source(self, _event=None):
        sheet = self.sources[self.source_picker.current()]
        if self.busy or (self.review is not None and self.review.source.sheet == sheet):
            return
        self._submit(lambda: initial_review(load_annotation_source(self.workbook, sheet=sheet)),
                     self._show_review, 'Reading annotations…')

    def _build(self, workbook: Path):
        scale = display_scale(self.window)

        def px(value):
            return round(value * scale)

        body = ttk.Frame(self.window, padding=px(14))
        body.pack(fill='both', expand=True)
        body.columnconfigure(0, weight=1)
        body.rowconfigure(4, weight=1)
        header = ttk.Frame(body)
        header.grid(row=0, column=0, sticky='ew')
        ttk.Label(header, text='ECN Review & Export', style='Section.TLabel').pack(side='left')
        self.source_picker = ttk.Combobox(header, state='readonly', width=21,
                                          values=[RT_SOURCES[key] for key in self.sources])
        self.source_picker.pack(side='right')
        self.source_picker.bind('<<ComboboxSelected>>', self._load_source)
        ttk.Label(header, text='RT source').pack(side='right', padx=px(8))
        ttk.Label(body, text=workbook.name, style='Muted.TLabel', width=1).grid(
            row=1, column=0, sticky='ew', pady=(px(2), px(10)))

        controls = ttk.Frame(body, style='Panel.TFrame', padding=px(10))
        controls.grid(row=2, column=0, sticky='ew')
        ttk.Label(controls, text='RT window ± (min)', style='Panel.TLabel').pack(side='left')
        self.rt_entry = ttk.Spinbox(controls, textvariable=self.rt, from_=.01, to=10, increment=.05, width=6)
        self.rt_entry.pack(side='left', padx=(px(6), px(10)))
        self.run_button = ttk.Button(controls, text='Run ECN', command=self._run, style='File.TButton')
        self.run_button.pack(side='left')
        ttk.Label(controls, text='Series', style='Panel.TLabel').pack(side='left', padx=(px(20), px(8)))
        self.series = ttk.Combobox(controls, width=20, values=('All annotations',), state='disabled')
        self.series.current(0)
        self.series.pack(side='left', fill='x', expand=True)
        self.series.bind('<<ComboboxSelected>>', lambda _event: self._select_series())
        ttk.Label(body, textvariable=self.status, style='Muted.TLabel', wraplength=px(830)).grid(
            row=3, column=0, sticky='w', pady=(px(8), px(10)))

        panes = ttk.Panedwindow(body, orient='horizontal')
        panes.grid(row=4, column=0, sticky='nsew')
        # Keep the tabular columns compact and give extra space to the plot.
        table = ttk.Frame(panes, width=px(590))
        table.grid_propagate(False)
        panes.add(table, weight=2)
        ttk.Style(self.window).configure('Review.Treeview', rowheight=px(27))
        self.table = ttk.Treeview(table, columns=[key for key, *_ in TABLE_FIELDS],
                                  show='headings', selectmode='browse', style='Review.Treeview')
        for key, title, width in TABLE_FIELDS:
            anchor = 'w' if key in {'lipid_name', 'ecn_status'} else 'center'
            self.table.heading(key, text=title, anchor=anchor)
            self.table.column(key, width=px(width), minwidth=px(width), anchor=anchor, stretch=key == 'lipid_name')
        self.table.tag_configure('outside_window', foreground=WARNING)
        self.table.tag_configure('isf', foreground=ISF_COLOR)
        self.table.tag_configure('alternate', background=ALTERNATE)
        ybar = ttk.Scrollbar(table, orient='vertical', command=self.table.yview)
        xbar = ttk.Scrollbar(table, orient='horizontal', command=self.table.xview)

        def scroll_range(first, last):
            xbar.set(first, last)
            if float(first) == 0 and float(last) == 1:
                xbar.grid_remove()
            else:
                xbar.grid()

        self.table.configure(yscrollcommand=ybar.set, xscrollcommand=scroll_range)
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        self.table.grid(row=0, column=0, sticky='nsew')
        ybar.grid(row=0, column=1, sticky='ns')
        xbar.grid(row=1, column=0, sticky='ew')
        pages = ttk.Frame(table)
        pages.grid(row=2, column=0, sticky='ew', pady=(px(6), 0))
        ttk.Label(pages, textvariable=self.page_label, style='Muted.TLabel').pack(side='left')
        self.next_button = ttk.Button(pages, text='Next', command=lambda: self._turn_page(1), state='disabled')
        self.next_button.pack(side='right')
        self.previous_button = ttk.Button(pages, text='Previous', command=lambda: self._turn_page(-1), state='disabled')
        self.previous_button.pack(side='right', padx=(0, px(6)))

        chart = ttk.Frame(panes, style='Bordered.TFrame', width=px(680), padding=1)
        chart.pack_propagate(False)
        panes.add(chart, weight=5)
        self.plot_header = ttk.Frame(chart, style='Panel.TFrame', padding=(px(18), px(13), px(18), px(4)))
        self.plot_header.columnconfigure(0, weight=1)
        self.fit_label = ttk.Label(self.plot_header, style='Section.Panel.TLabel')
        self.fit_label.grid(row=0, column=0, sticky='w')
        self.legend = ttk.Frame(self.plot_header, style='Panel.TFrame')

        def legend_key(title, symbol, color):
            key = ttk.Frame(self.legend, style='Panel.TFrame')
            ttk.Label(key, text=symbol, foreground=color, style='Panel.TLabel',
                      font=('Segoe UI', 13 if symbol == '●' else 11)).pack(side='left', padx=(0, px(5)))
            label = ttk.Label(key, text=title, style='Panel.TLabel')
            label.pack(side='left')
            return key, label

        within_key, self.within_label = legend_key('Within window', '●', ACCENT)
        outside_key, self.outside_label = legend_key('Outside window', '○', WARNING)
        self.isf_key, _ = legend_key('Suspected ISF', '●', ISF_COLOR)
        within_key.pack(side='left', padx=(0, px(14)))
        outside_key.pack(side='left', padx=(0, px(14)))
        self.plot_header.bind('<Configure>', lambda event: self._layout_heading(event.width))
        self.figure = Figure(figsize=(6.8, 4.6), dpi=100, facecolor=PANEL, layout='constrained')
        self.figure.get_layout_engine().set(w_pad=.13, h_pad=.11)
        self.canvas = FigureCanvasTkAgg(self.figure, master=chart)
        plot = self.canvas.get_tk_widget()
        plot.pack(fill='both', expand=True)

        def fit_mapped_plot():
            # TkAgg may update the monitor DPI after the initial size notification.
            size = (plot.winfo_width(), plot.winfo_height())
            if min(size) > 1 and size != self.canvas.get_width_height(physical=True):
                plot.event_generate('<Configure>', width=size[0], height=size[1])

        plot.bind('<Map>', lambda _event: plot.after_idle(fit_mapped_plot), add='+')
        self._draw_plot(None)

        footer = ttk.Frame(body)
        footer.grid(row=5, column=0, sticky='ew', pady=(px(10), 0))
        self.merge_box = ttk.Checkbutton(footer, text='Merge repeats', variable=self.merge, command=self._clear_review)
        self.merge_box.pack(side='left')
        self.isf_box = ttk.Checkbutton(footer, variable=self.exclude_isf, command=self._update_isf_filter)
        self.export_button = ttk.Button(footer, text='Export', command=self._export, style='Primary.TButton')
        self.export_button.pack(side='right')
        self.progress = ttk.Progressbar(footer, length=px(92), mode='indeterminate')
        ttk.Label(footer, textvariable=self.feedback, style='Muted.TLabel', width=1,
                  anchor='e').pack(side='right', fill='x', expand=True, padx=px(10))

    def _refresh_controls(self):
        available = self.review is not None and not self.busy
        fit_possible = available and not self.review.rows.empty
        self.run_button.configure(state='normal' if fit_possible else 'disabled')
        self.rt_entry.configure(state='normal' if fit_possible else 'disabled')
        self.series.configure(state='readonly' if available else 'disabled')
        self.source_picker.configure(state='readonly' if not self.busy and len(self.sources) > 1 else 'disabled')
        can_merge = fit_possible and (self.review.source.by_spectrum or len(self.review.source.samples) > 1)
        self.merge_box.configure(state='normal' if can_merge else 'disabled')
        self.isf_box.configure(state='normal' if fit_possible else 'disabled')
        self.export_button.configure(text='Saving…' if self.saving else 'Export', state='normal' if available else 'disabled')

    def _submit(self, work, done, message: str):
        result = Queue()
        self.busy = True
        self.status.set(message)
        self.feedback.set('')
        self._refresh_controls()
        started = monotonic()
        if self.saving:
            self.progress.pack(side='right', before=self.export_button, padx=8)
            self.progress.start(15)

        def execute():
            try:
                result.put((None, work()))
            except Exception as exc:
                result.put((exc, None))

        def poll():
            try:
                error, value = result.get_nowait()
            except Empty:
                if self.saving:
                    self.feedback.set(f'Saving workbook…  {int(monotonic() - started)} s')
                self.timer = self.window.after(100, poll)
                return
            self.timer = None
            self.busy = self.saving = False
            self.progress.stop()
            self.progress.pack_forget()
            self.feedback.set('')
            if error is not None:
                if self.review is not None:
                    self.source_picker.current(self.sources.index(self.review.source.sheet))
                    if self.review.rt_window_min is not None:
                        self.exclude_isf.set(self.review.exclude_isf)
                self._show_summary()
                self._refresh_controls()
                self.feedback.set('Failed · see details')
                messagebox.showerror('ECN Review & Export', str(error), parent=self.window)
                return
            self._refresh_controls()
            done(value)
            self._refresh_controls()

        self.timer = self.window.after(60, poll)
        try:
            gc.collect()
            Thread(target=execute, daemon=not self.saving).start()
        except Exception as exc:
            result.put((exc, None))

    def _show_summary(self):
        if self.review is None or self.review.rows.empty:
            self.status.set('Could not load annotations.' if self.review is None else 'No annotations in this sheet.')
            return
        rows = self.review.rows
        if self.review.rt_window_min is None:
            if self.merge.get():
                self.status.set(f'{len(rows)} candidates   ·   Merge on export   ·   Run ECN to check retention times.')
            elif self.review.source.by_spectrum:
                self.status.set(f'{len(rows)} candidates   ·   {rows.xcms_peak_id.isna().sum()} without a unique peak   ·   '
                                'Run ECN to check retention times.')
            else:
                self.status.set(f'{len(rows)} candidates   ·   Run ECN or export the annotation table.')
            return
        counts = rows.loc[self.selected, 'ecn_status'].map(STATUS_NAMES).value_counts()
        parts = [f'{len(rows)} candidates']
        parts.extend(f'{counts[label]} {label}' for label in
                     ('ECN Verified', 'IUP Verified', 'Outside window', 'IUP Failed', 'Unmodeled')
                     if counts.get(label, 0))
        parts.append(f'{self.selected.sum()} kept')
        if len(self.review.source.samples) > 1:
            alignment = self.review.alignment
            n = 0
            if alignment is not None:
                offsets = alignment.offsets
                shared = offsets.groupby(['cohort', 'polarity']).sample_id.transform('size').gt(1)
                n = offsets.loc[shared, 'sample_id'].nunique()
            self.feedback.set(f'{n} of {len(self.review.source.samples)} samples aligned' if n
                              else 'Insufficient anchors · separate fits')
        self.status.set('   ·   '.join(parts))

    def _show_review(self, review):
        if self.review is None or self.review.source.sheet != review.source.sheet:
            self.merge.set(review.source.by_spectrum or len(review.source.samples) > 1)
            self.exclude_isf.set(bool(review.rows.possible_isf.notna().any()))
        count = int(review.rows.possible_isf.notna().sum())
        if count:
            self.isf_box.configure(text=f'Exclude coeluting ions ({count})')
            self.isf_box.pack(side='left', after=self.merge_box, padx=12)
        else:
            self.isf_box.pack_forget()
        self.review = review
        groups = {}
        if review.alignment is not None:
            for key, members in review.alignment.offsets.groupby(['cohort', 'polarity']):
                if len(members) > 1:
                    groups[key] = ', '.join(members.sample_id) if len(members) <= 3 else f'{len(members)} samples'
        labels = []
        for row in review.models.itertuples():
            samples = groups.get((row.sample_id, row.polarity), row.sample_id)
            name = row.ecn_family.replace('x:y', f'x:{row.acyl_double_bonds}')
            labels.append(f'{samples} · {name} · {row.adduct}')
        self.series.configure(values=('All annotations', *labels))
        self.series.current(1 if labels else 0)
        by_spectrum = review.source.by_spectrum
        self.table.heading('ecn_rt_min', text='MS2 RT' if by_spectrum else 'ECN RT')
        self.selected = annotation_selection(review, exclude_isf=self.exclude_isf.get()).eq('selected')
        self._select_series()
        self._show_summary()

    def _update_isf_filter(self):
        if self.review is None:
            return
        if self.review.rt_window_min is not None:
            review, exclude = self.review, self.exclude_isf.get()
            series = self.series.get()

            def show(result):
                self._show_review(result)
                if series in self.series.cget('values'):
                    self.series.set(series)
                    self._select_series()

            self._submit(lambda: refit_coelution(review, exclude), show, 'Updating ECN fit…')
        else:
            self.selected = annotation_selection(self.review, exclude_isf=self.exclude_isf.get()).eq('selected')
            self._show_page()
            self._show_summary()

    def _clear_review(self, *_args):
        if self.review is not None and self.review.rt_window_min is not None:
            self._show_review(initial_review(self.review.source))
            self.feedback.set('Settings changed · Run ECN again')
            self._refresh_controls()
        elif self.review is not None:
            self._show_summary()
            self._show_page()

    def _run(self):
        if self.busy or self.review is None:
            return
        try:
            window = float(self.rt.get())
        except ValueError:
            messagebox.showerror('RT window', 'Enter the RT window in minutes.', parent=self.window)
            return
        source = self.review.source
        merge = self.merge.get()
        message = 'Aligning MS1 features and fitting ECN…' if len(source.samples) > 1 else 'Fitting ECN series…'
        exclude_isf = self.exclude_isf.get()
        self._submit(lambda: assess_ecn(source, window, merge_repeats=merge, exclude_isf=exclude_isf),
                     self._show_review, message)

    def _select_series(self):
        model_index = self.series.current() - 1
        self.visible = self.review.rows
        model = None if model_index < 0 else self.review.models.iloc[model_index]
        if model is not None:
            self.visible = self.visible.loc[self.visible.model_id.eq(model.model_id).fillna(False)]
        self.page = 0
        self._show_page()
        self._draw_plot(model)

    def _turn_page(self, direction):
        self.page = max(0, min((len(self.visible) - 1) // PAGE_SIZE, self.page + direction))
        self._show_page()

    def _show_page(self):
        self.table.delete(*self.table.get_children())
        start = self.page * PAGE_SIZE
        items = self.visible.iloc[start:start + PAGE_SIZE]
        for index, row in enumerate(items.itertuples()):
            times = [f'{value:.3f}'.replace('-0.000', '0.000') if pd.notna(value) else ''
                     for value in (row.ecn_rt_min, row.predicted_rt_min, row.delta_rt_min)]
            score = f'{row.total_score:.2f}' if pd.notna(row.total_score) else ''
            pending = self.review.rt_window_min is None and self.merge.get()
            keep = '✓' if not pending and self.selected.loc[row.Index] else ''
            status = STATUS_NAMES[row.ecn_status]
            suspect = pd.notna(row.possible_isf)
            if suspect and self.exclude_isf.get():
                status = 'Suspected ISF'
            isotope = getattr(row, 'possible_isotope', None)
            name = row.lipid_name
            if pd.notna(isotope) and str(isotope).strip():
                name = f'[{str(isotope).split()[0]}?]  {name}'
            values = (row.sample_id, name, *times, score, status, keep)
            tag = 'isf' if suspect else row.ecn_status
            self.table.insert('', 'end', values=values, tags=(tag, 'alternate') if index % 2 else (tag,))
        count, last = len(self.visible), start + len(items)
        self.page_label.set(f'{start+1}–{last} of {count}' if count else '0 annotations')
        self.previous_button.configure(state='normal' if self.page else 'disabled')
        self.next_button.configure(state='normal' if last < count else 'disabled')

    def _layout_heading(self, width):
        available = width / display_scale(self.window)
        compact = available < 435
        self.within_label.configure(text='Within' if compact else 'Within window')
        self.outside_label.configure(text='Outside' if compact else 'Outside window')
        # Wrap the legend before it crowds out the fit or its R².
        if available < (615 if self.isf_key.winfo_manager() else 505):
            self.legend.grid(row=1, column=0, columnspan=2, sticky='w')
        else:
            self.legend.grid(row=0, column=1, columnspan=1, sticky='e')

    def _draw_plot(self, model):
        self.figure.clear()
        axis = self.figure.add_subplot(111)
        if model is None:
            self.plot_header.pack_forget()
            axis.set_axis_off()
            axis.text(.5, .5, 'Select a fitted series', transform=axis.transAxes, ha='center', va='center', color=MUTED)
        else:
            self.fit_label.configure(text=f'{model.fit_type} fit   ·   R² = {model.r_squared:.4f}')
            self.plot_header.pack(side='top', fill='x', before=self.canvas.get_tk_widget())
            start, stop = model.fit_carbon_min, model.fit_carbon_max
            x = self.visible.acyl_carbon
            rt = self.visible.ecn_rt_min - self.visible.rt_shift_min
            suspect = self.visible.possible_isf.notna()
            if suspect.any():
                self.isf_key.pack(side='left')
                # An excluded point remains visible but is never plotted as a verified inlier.
                axis.scatter(x[suspect], rt[suspect], marker='o', s=64, facecolor=ISF_COLOR,
                             edgecolor=PANEL, linewidth=1.05, zorder=4)
            else:
                self.isf_key.pack_forget()
            self._layout_heading(self.plot_header.winfo_width())
            interval = np.linspace(min(x.min(), start), max(x.max(), stop), 150)
            window = self.review.rt_window_min
            predicted = predict_values(model.fit_type, model.coefficients, interval)
            axis.fill_between(interval, predicted - window, predicted + window,
                              color=SELECTION, alpha=.68, linewidth=0, zorder=1)
            for low, high in ((interval[0], start), (stop, interval[-1])):
                if low < high:
                    extension = np.linspace(low, high, 60)
                    axis.plot(extension, predict_values(model.fit_type, model.coefficients, extension),
                              color=ACCENT, linestyle='--', linewidth=1.25, zorder=2)
            fitted = np.linspace(start, stop, 150)
            axis.plot(fitted, predict_values(model.fit_type, model.coefficients, fitted),
                      color=ACCENT, linewidth=1.5, solid_capstyle='round', zorder=2)
            outside = self.visible.ecn_status.eq('outside_window') & ~suspect
            inside = ~outside & ~suspect
            axis.scatter(x[inside], rt[inside], facecolor=ACCENT, edgecolor=PANEL,
                         linewidth=1.05, s=58, zorder=3)
            axis.scatter(x[outside], rt[outside], facecolor=PANEL, edgecolor=WARNING,
                         linewidth=1.35, s=46, zorder=3)
            style_review_axis(axis, grid=False)
            axis.margins(x=.052, y=.065)
            axis.xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True, steps=[1, 2, 5, 10]))
            axis.yaxis.set_major_locator(MaxNLocator(nbins='auto', steps=[1, 2, 2.5, 5, 10]))
            axis.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
            axis.tick_params(labelsize=10, pad=5, direction='out', length=3.5, colors=INK, width=.8)
            axis.spines[['bottom', 'left']].set_color(MUTED)
            label = 'N-acyl carbon number' if '/' in model.ecn_family else 'Long-chain base carbon number'
            axis.set_xlabel(label, fontsize=11, color=INK, labelpad=9)
            axis.set_ylabel('Retention time (min)', fontsize=11, color=INK, labelpad=9)
        self.canvas.draw_idle()

    def _export(self):
        if self.busy or self.review is None:
            return
        review = self.review
        merge = self.merge.get()
        exclude_isf = self.exclude_isf.get()
        reviewed = review.rt_window_min is not None
        self.feedback.set('Choose where to save…')
        self.window.update_idletasks()
        try:
            default = annotation_export_name(review.source.path, review.source.sheet, reviewed=reviewed)
            self.window.grab_release()
            name = filedialog.asksaveasfilename(
                parent=self.window, title='Export annotations', defaultextension='.xlsx',
                filetypes=[('Excel workbook', '*.xlsx')], initialdir=str(review.source.path.parent),
                initialfile=default)
        except Exception as exc:
            self.feedback.set('Save window could not open')
            messagebox.showerror('Export', str(exc), parent=self.window)
            return
        finally:
            if self.window.winfo_exists():
                self.window.grab_set()
        if not name:
            self.feedback.set('Export cancelled')
            return

        details = []
        if exclude_isf:
            count = int(review.rows.possible_isf.notna().sum())
            details.append(f'Excluded {count} coeluting candidates before merging.')

        def save():
            if not reviewed:
                return export_annotations(review.source, Path(name), merge_repeats=merge,
                                          on_gap=details.append, exclude_isf=exclude_isf)
            return export_annotation_report(review, Path(name), on_gap=details.append, exclude_isf=exclude_isf)

        def saved(path):
            self._show_summary()
            self.feedback.set('Exported')
            message = '\n'.join([f'Saved the Excel workbook to\n{path}', *details])
            messagebox.showinfo('Export complete', message, parent=self.window)

        self.saving = True
        message = ('Checking missing MS1 areas and saving…' if merge and review.source.xcms_inputs
                   else f'Saving {Path(name).name}…')
        self._submit(save, saved, message)

    def _close(self):
        if not self.saving:
            self.window.destroy()

    def _cancel_poll(self, event):
        if event.widget is self.window and self.timer is not None:
            self.window.after_cancel(self.timer)
