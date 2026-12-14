"""centWave settings and contextual explanations for the desktop workflow."""
from __future__ import annotations

import locale
import tkinter as tk
from tkinter import font as tkfont, ttk

from .gui_theme import UI_FONT, display_scale
from .untargeted import UntargetedConfig, XCMS_CENTERS, validate_xcms_options


_FIELDS = (
    ("xcms_roi_ppm", "ROI tolerance (ppm)", float, ()),
    ("xcms_prefilter_scans", "Prefilter scans", int, ()),
    ("xcms_prefilter_intensity", "Prefilter intensity", float, ()),
    ("xcms_mzdiff", "Minimum m/z difference (Da)", float, ()),
    ("xcms_mz_center_fun", "m/z center", str, XCMS_CENTERS),
    ("xcms_integrate", "Integration method", int, ("1", "2")),
)
# Column 0 is English, column 1 is Simplified Chinese.
_HELP = {
    "xcms_roi_ppm": (
        "Allowed m/z drift when tracking an ion across MS1 scans. Auto follows MS1 ppm or uses 10 ppm in Da mode.",
        "追踪同一离子时，相邻扫描允许的 m/z 偏差。自动跟随 MS1 容差，Da 模式用 10 ppm。"),
    "xcms_prefilter_scans": (
        "Minimum number of signals in one ion trace that must reach the intensity below.",
        "同一条离子轨迹中，强度达标的扫描次数至少要达到此值。"),
    "xcms_prefilter_intensity": (
        "Minimum signal intensity for a scan to count toward the prefilter. Auto follows Noise threshold.",
        "信号强度达到此值的扫描才计入预筛次数。自动跟随主页面的噪声阈值。"),
    "xcms_mzdiff": (
        "For peaks overlapping in time, −0.001 Da allows an m/z overlap of 0.0005 Da. At 0.0015 Da overlap, "
        "only the larger-area peak remains.",
        "两峰保留时间重叠时，负值允许 m/z 范围部分重叠。设为 −0.001 Da 时，重叠 0.0005 Da 可保留两峰，"
        "重叠 0.0015 Da 则只保留面积较大的峰。"),
    "xcms_fitgauss": (
        "Fit a Gaussian curve to each peak. This mainly affects the peak RT reported by XCMS.",
        "对色谱峰做高斯拟合，主要影响 XCMS 报告的峰保留时间。"),
}
_CENTER_HELP = {
    "wMean": ("Use the intensity-weighted mean m/z across the peak.",
              "对整个色谱峰内的 m/z 加权平均，强度越高的点权重越大。"),
    "mean": ("Use the arithmetic mean m/z across the peak.",
             "用整个色谱峰内所有 m/z 的算术平均值，各点权重相同。"),
    "apex": ("Use the m/z at the highest point of the peak.",
             "只取色谱峰最高点对应的 m/z。"),
    "wMeanApex3": ("Weight the apex and its two adjacent m/z values by intensity.",
                   "取峰顶和左右相邻各一点的 m/z，按信号强度加权平均。"),
    "meanApex3": ("Average the m/z at the apex and the adjacent point on each side.",
                  "取峰顶和左右相邻各一点的 m/z，计算三点的算术平均值。"),
}
_INTEGRATION_HELP = {
    "1": ("Find peak boundaries on the wavelet-filtered signal. Less sensitive to noise.",
          "在小波滤波后的信号上寻找积分起止点，受噪声影响较小。"),
    "2": ("Find peak boundaries on the raw signal. More sensitive to noise.",
          "在原始信号上寻找积分起止点，边界更贴近原始曲线，也更容易受噪声影响。"),
}


class XcmsSettingsDialog(tk.Toplevel):
    def __init__(self, parent, options, automatic, on_apply):
        super().__init__(parent)
        self.title("XCMS peak detection")
        self.transient(parent)
        self.resizable(False, False)
        self.automatic = automatic
        self.on_apply = on_apply
        self.values = {}
        self.follow = {}
        self.help_labels = {}
        self.warning = tk.StringVar(self)
        self.gaussian = tk.BooleanVar(self)
        scale = display_scale(parent)

        def px(value):
            return round(value * scale)

        panel = ttk.Frame(self, padding=px(16))
        panel.pack(fill=tk.BOTH, expand=True)
        ttk.Label(panel, text="centWave settings", style="Section.TLabel").grid(
            row=0, column=0, columnspan=3, sticky="w", pady=(0, px(10)))
        chinese_font = "Microsoft YaHei UI"
        self.help_font = (chinese_font, UI_FONT[1]) if chinese_font in tkfont.families(self) else UI_FONT
        self.language = ttk.Combobox(panel, state="readonly", width=14, font=self.help_font,
                                     values=("English help", "中文说明"))
        self.language.grid(row=0, column=3, sticky="e", pady=(0, px(10)))
        language = (locale.getlocale()[0] or "").lower()
        self.language.current(1 if language.startswith(("zh", "chinese")) else 0)
        self.language.bind("<<ComboboxSelected>>", self._refresh_help)

        table = ttk.Frame(panel, style="Panel.TFrame", padding=(px(12), px(6)))
        table.grid(row=1, column=0, columnspan=4, sticky="ew")
        for row, (key, label, _, choices) in enumerate(_FIELDS):
            ttk.Label(table, text=label, style="Panel.TLabel").grid(row=row, column=0, sticky="w", padx=(0, px(16)))
            var = self.values[key] = tk.StringVar(self)
            if choices:
                widget = ttk.Combobox(table, values=choices, state="readonly", width=14, textvariable=var)
                widget.bind("<<ComboboxSelected>>", self._refresh_help)
            else:
                widget = ttk.Entry(table, textvariable=var, width=10)
            widget.grid(row=row, column=1, sticky="ew", columnspan=1 if key in automatic else 2, pady=px(7))
            if key in automatic:
                follow = self.follow[key] = tk.BooleanVar(self)
                ttk.Checkbutton(table, text="Auto", variable=follow, style="Panel.TCheckbutton",
                                command=lambda k=key: self._toggle_auto(k)).grid(
                                    row=row, column=2, sticky="w", padx=(px(8), 0))
                var.trace_add("write", lambda *_, flag=follow: flag.set(False))

        ttk.Label(table, text="Fit Gaussian peaks", style="Panel.TLabel").grid(
            row=len(_FIELDS), column=0, sticky="w")
        ttk.Checkbutton(table, text="Enabled", variable=self.gaussian, style="Panel.TCheckbutton").grid(
            row=len(_FIELDS), column=1, columnspan=2, sticky="w", pady=px(7))
        table.columnconfigure(3, minsize=px(388), weight=1)
        for row, key in enumerate([*self.values, "xcms_fitgauss"]):
            table.rowconfigure(row, minsize=px(53))
            hint = self.help_labels[key] = ttk.Label(table, style="Muted.Panel.TLabel", justify=tk.LEFT,
                                                    wraplength=px(364))
            hint.grid(row=row, column=3, sticky="w", padx=(px(20), 0), pady=px(5))

        ttk.Label(panel, textvariable=self.warning, style="Warning.TLabel").grid(
            row=2, column=0, columnspan=4, sticky="w")
        buttons = ttk.Frame(panel)
        buttons.grid(row=3, column=0, columnspan=4, sticky="ew")
        ttk.Button(buttons, text="Defaults", command=lambda: self._populate({})).pack(side=tk.LEFT)
        ttk.Button(buttons, text="Apply", style="Primary.TButton", command=self._apply).pack(side=tk.RIGHT)
        ttk.Button(buttons, text="Cancel", command=self.destroy).pack(side=tk.RIGHT, padx=px(8))
        self._populate(options)
        self.bind("<Escape>", lambda _event: self.destroy())
        if parent.winfo_ismapped():
            self.tk.call("tk::PlaceWindow", self._w, "widget", parent._w)
        self.grab_set()

    def _refresh_help(self, _event=None):
        index = self.language.current()
        messages = dict(_HELP, xcms_mz_center_fun=_CENTER_HELP[self.values["xcms_mz_center_fun"].get()],
                        xcms_integrate=_INTEGRATION_HELP[self.values["xcms_integrate"].get()])
        for key, text in messages.items():
            self.help_labels[key].configure(text=text[index], font=self.help_font if index else UI_FONT)

    def _set_auto(self, key):
        value = self.automatic[key]
        self.values[key].set(str(int(value)) if float(value).is_integer() else str(value))
        # Set the flag last because direct edits switch this field to manual mode.
        self.follow[key].set(True)

    def _toggle_auto(self, key):
        if self.follow[key].get():
            self._set_auto(key)

    def _populate(self, options):
        for key, var in self.values.items():
            value = options.get(key, UntargetedConfig.__dataclass_fields__[key].default)
            if value is None:
                self._set_auto(key)
            else:
                var.set(str(value))
        self.gaussian.set(options.get("xcms_fitgauss", False))
        self.warning.set("")
        self._refresh_help()

    def _apply(self):
        options = {"xcms_fitgauss": self.gaussian.get()}
        for key, label, convert, _ in _FIELDS:
            if key in self.follow and self.follow[key].get():
                options[key] = None
                continue
            try:
                options[key] = convert(self.values[key].get().strip())
            except ValueError:
                self.warning.set(f"Enter a valid number for {label}.")
                return
        try:
            validate_xcms_options(options)
        except ValueError as exc:
            self.warning.set(str(exc))
            return
        self.on_apply(options)
        self.destroy()
