"""Shared presentation for the Tk desktop windows and their review plots."""

import sys
from tkinter import font as tkfont, ttk


BACKGROUND = "#F3F5F7"
PANEL = "#FFFFFF"
HEADER = "#EDF1F5"
BORDER = "#CBD3DC"
RULE = "#E0E5EA"
INK = "#1D2935"
MUTED = "#526272"
DISABLED = "#6E7883"
AXIS = "#98A2AC"
ACCENT = "#355B76"
SELECTION = "#DFEAF2"
ALTERNATE = "#F7F9FB"
WARNING = "#954223"
UI_FONT = ("Segoe UI", 10)


def enable_windows_dpi():
    """Opt in before Tk creates any HWND. Leave an existing host policy alone."""
    if sys.platform != "win32":
        return
    import ctypes

    try:
        # PER_MONITOR_AWARE_V2 keeps Windows from upscaling a 96 dpi bitmap.
        ctypes.windll.user32.SetProcessDpiAwarenessContext(ctypes.c_void_p(-4))
    except AttributeError:
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(2)
        except (AttributeError, OSError):
            ctypes.windll.user32.SetProcessDPIAware()


def display_scale(window):
    """Convert 96 dpi layout distances to pixels. Tk already scales point fonts."""
    return round(window.winfo_fpixels("1i")) / 96


def size_window(window, width, height, min_width, min_height):
    """Fit the client area to the display, allowing for the taskbar and caption."""
    scale = display_scale(window)
    screen_w, screen_h = window.winfo_screenwidth(), window.winfo_screenheight()
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        work = wintypes.RECT()
        if ctypes.windll.user32.SystemParametersInfoW(48, 0, ctypes.byref(work), 0):
            screen_w, screen_h = work.right - work.left, work.bottom - work.top
    available_w = screen_w - round(24 * scale)
    available_h = screen_h - round(48 * scale)
    if window.master is None:
        # On small screens reduce logical dimensions uniformly while retaining
        # native rasterization. Change Tk scaling only before building the UI.
        fit = min(available_w / min_width, available_h / min_height)
        if fit < scale:
            window.tk.call("tk", "scaling", fit * 96 / 72)
            scale = display_scale(window)
    window.minsize(min(round(min_width * scale), available_w), min(round(min_height * scale), available_h))
    window.geometry(f"{min(round(width * scale), available_w)}x{min(round(height * scale), available_h)}")


def configure_desktop_style(root):
    style = ttk.Style(root)
    style.theme_use("clam")
    root.configure(background=BACKGROUND)
    scale = display_scale(root)

    def px(value):
        return round(value * scale)

    def pad(*values):
        return tuple(px(v) for v in values)

    def heading(size):
        return ("Segoe UI Semibold", size) if sys.platform == "win32" else (UI_FONT[0], size, "bold")

    style.configure(".", font=UI_FONT, background=BACKGROUND, foreground=INK,
                    bordercolor=BORDER, lightcolor=BORDER, darkcolor=BORDER,
                    focuscolor=ACCENT, troughcolor=HEADER,
                    selectbackground=SELECTION, selectforeground=INK)
    style.map(".", foreground=[("disabled", DISABLED)])
    style.configure("Panel.TFrame", background=PANEL)
    style.configure("Bordered.TFrame", background=RULE)
    style.configure("TLabel", background=BACKGROUND, foreground=INK)
    style.configure("Muted.TLabel", foreground=MUTED)
    style.configure("Warning.TLabel", foreground=WARNING)
    style.configure("Heading.TLabel", background=PANEL, font=heading(14))
    style.configure("Section.TLabel", font=heading(11))
    style.configure("Panel.TLabel", background=PANEL)
    style.configure("Section.Panel.TLabel", font=heading(11))
    style.configure("Muted.Panel.TLabel", foreground=MUTED)
    style.configure("TSeparator", background=RULE)

    style.configure("TButton", padding=pad(11, 5), background=PANEL, foreground=INK,
                    relief="flat", borderwidth=1, focusthickness=1, font=heading(10))
    style.map("TButton", background=[("disabled", BACKGROUND), ("pressed", SELECTION), ("active", HEADER)],
              bordercolor=[("focus", ACCENT)], foreground=[("disabled", DISABLED)])
    style.configure("Primary.TButton", background=ACCENT, foreground=PANEL, padding=pad(16, 6),
                    bordercolor=ACCENT, lightcolor=ACCENT, darkcolor=ACCENT, focuscolor=PANEL)
    style.map("Primary.TButton",
              background=[("disabled", RULE), ("pressed", "#233F55"), ("active", "#2B4D67")],
              bordercolor=[("disabled", RULE), ("focus", INK)],
              lightcolor=[("disabled", RULE)], darkcolor=[("disabled", RULE)],
              foreground=[("disabled", DISABLED), ("!disabled", PANEL)])
    style.configure("File.TButton", background=HEADER, foreground=ACCENT)
    style.map("File.TButton", background=[("disabled", BACKGROUND), ("pressed", BORDER), ("active", SELECTION)])
    style.configure("Quiet.TButton", background=PANEL, bordercolor=PANEL, lightcolor=PANEL,
                    darkcolor=PANEL, foreground=ACCENT, padding=pad(7, 3))

    # The editable part of ttk fields uses a widget font, not the style font.
    for field in ("TEntry", "TSpinbox", "TCombobox"):
        root.option_add(f"*{field}.font", UI_FONT)
        style.configure(field, fieldbackground=PANEL, foreground=INK, insertcolor=INK,
                        borderwidth=1, padding=pad(7, 5), relief="flat")
        style.map(field, fieldbackground=[("disabled", BACKGROUND), ("readonly", PANEL)],
                  foreground=[("disabled", DISABLED)], bordercolor=[("focus", ACCENT)],
                  lightcolor=[("focus", ACCENT)], darkcolor=[("focus", ACCENT)])
    for field in ("TSpinbox", "TCombobox"):
        style.configure(field, background=ALTERNATE, arrowsize=px(13), arrowcolor=MUTED)
        style.map(field, background=[("disabled", BACKGROUND), ("active", HEADER)],
                  arrowcolor=[("disabled", DISABLED)])
    root.option_add("*TCombobox*Listbox.font", UI_FONT)
    root.option_add("*TCombobox*Listbox.background", PANEL)
    root.option_add("*TCombobox*Listbox.foreground", INK)
    root.option_add("*TCombobox*Listbox.selectBackground", SELECTION)
    root.option_add("*TCombobox*Listbox.selectForeground", INK)
    # Keep the Clam layout and keyboard focus, but use a tick instead of its X.
    # The element is shared by all windows in this Tcl interpreter.
    indicator = "Tick.indicator"
    if indicator not in style.element_names():
        source = "vista" if "vista" in style.theme_names() else "alt"
        style.element_create(indicator, "from", source, "Checkbutton.indicator")
    layout = style.layout("TCheckbutton")
    children = layout[0][1]["children"]
    children[0] = (indicator, children[0][1])
    style.layout("TCheckbutton", layout)
    style.configure("TCheckbutton", background=BACKGROUND, foreground=INK, padding=pad(0, 2),
                    indicatormargin=pad(0, 0, 5, 0), indicatorbackground=PANEL, indicatorforeground=ACCENT)
    style.configure("Panel.TCheckbutton", background=PANEL)
    style.map("TCheckbutton", background=[("disabled", BACKGROUND), ("active", BACKGROUND)],
              indicatorbackground=[("disabled", HEADER), ("selected", SELECTION)],
              indicatorforeground=[("disabled", DISABLED), ("selected", ACCENT)])

    style.map("Panel.TCheckbutton", background=[("disabled", PANEL), ("active", PANEL)])
    style.configure("TNotebook", background=PANEL, borderwidth=0, bordercolor=RULE,
                    lightcolor=RULE, darkcolor=RULE)
    style.configure("TNotebook.Tab", padding=pad(18, 13), background=PANEL,
                    foreground=MUTED, font=heading(10), borderwidth=0,
                    lightcolor=PANEL, darkcolor=PANEL, bordercolor=PANEL)
    style.map("TNotebook.Tab", background=[("selected", SELECTION), ("active", ALTERNATE)],
              foreground=[("selected", ACCENT)], expand=[("selected", (0, 0, 0, 0))],
              padding=[("selected", pad(18, 13)), ("!selected", pad(18, 13))])

    line_height = tkfont.Font(root=root, font=UI_FONT).metrics("linespace")
    style.configure("Treeview", background=PANEL, fieldbackground=PANEL, foreground=INK, font=UI_FONT,
                    rowheight=line_height + px(13), borderwidth=0, relief="flat")
    style.configure("Treeview.Item", padding=pad(5, 0))
    style.configure("Treeview.Cell", padding=pad(5, 0))
    style.configure("Treeview.Heading", background=HEADER, foreground=INK, relief="flat",
                    padding=pad(6, 7), font=heading(10))
    style.map("Treeview", background=[("selected", SELECTION)], foreground=[("selected", INK)])
    style.map("Treeview.Heading", background=[("pressed", SELECTION), ("active", RULE)])
    style.configure("TPanedwindow", background=BACKGROUND, sashwidth=px(10), sashrelief="flat")
    style.configure("Sash", sashthickness=px(10))
    style.configure("TScrollbar", background=BORDER, troughcolor=ALTERNATE, arrowcolor=MUTED,
                    borderwidth=0, arrowsize=px(12), gripcount=0, relief="flat",
                    lightcolor=BORDER, darkcolor=BORDER)
    style.map("TScrollbar", background=[("active", AXIS)])
    style.configure("Horizontal.TProgressbar", background=ACCENT, troughcolor=HEADER,
                    lightcolor=ACCENT, darkcolor=ACCENT, thickness=px(5), borderwidth=0)


def style_review_axis(axis, *, grid=True):
    axis.set_facecolor(PANEL)
    axis.spines[["top", "right"]].set_visible(False)
    axis.spines[["bottom", "left"]].set_color(AXIS)
    axis.spines[["bottom", "left"]].set_linewidth(.75)
    axis.set_axisbelow(True)
    axis.grid(False, which="both")
    if grid:
        axis.grid(axis="y", color=RULE, linewidth=.6)
    axis.tick_params(colors=MUTED, labelsize=9, length=3, width=.7)
