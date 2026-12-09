"""Look and feel for the GUI: a neutral, compact "scientific instrument" theme
(think COMSOL / ParaView), Palatino for labels and titles, monospace for
numbers, and a publication-style matplotlib look (inward ticks on all sides,
minor ticks, perceptually uniform colour maps).

Pure Tk/ttk: no extra packages or DLLs needed.
"""
from __future__ import annotations

import tkinter as tk
from tkinter import font as tkfont
from tkinter import ttk

BG = "#e6e8eb"          # window / chrome
PANEL = "#f4f5f7"       # panels
CARD = PANEL            # alias used by older code
BORDER = "#aab1bb"
RULE = "#cfd4da"
TEXT = "#17202b"
MUTED = "#5c6775"
ACCENT = "#1d5fa6"      # steel blue
ACCENT_DARK = "#154a82"
ACCENT_SOFT = "#d9e5f3"
FIELD = "#ffffff"
HEADER_BG = "#1f2833"   # dark title bar / status bar
HEADER_FG = "#e8edf3"
HEADER_MUTED = "#93a1b3"
LOG_BG = "#11161d"
LOG_FG = "#b9f6ca"      # phosphor-green console

SERIF_CANDIDATES = ["Palatino Linotype", "Palatino", "Book Antiqua", "TeX Gyre Pagella",
                    "URW Palladio L", "P052", "Georgia", "DejaVu Serif"]
MONO_CANDIDATES = ["Consolas", "Cascadia Mono", "Menlo", "DejaVu Sans Mono", "Liberation Mono", "Courier New"]
_FAMILY = None
_MONO = None


def _pick(cands, fallback):
    installed = {f.lower(): f for f in tkfont.families()}
    return next((installed[c.lower()] for c in cands if c.lower() in installed), fallback)


def font_family() -> str:
    """Palatino (or the closest installed equivalent)."""
    global _FAMILY
    if _FAMILY is None:
        try:
            _FAMILY = _pick(SERIF_CANDIDATES, "Times")
        except (RuntimeError, tk.TclError):  # no Tk root yet
            return SERIF_CANDIDATES[0]
    return _FAMILY


def mono_family() -> str:
    global _MONO
    if _MONO is None:
        try:
            _MONO = _pick(MONO_CANDIDATES, "Courier")
        except (RuntimeError, tk.TclError):
            return MONO_CANDIDATES[0]
    return _MONO


def apply(root: tk.Tk) -> None:
    fam, mono = font_family(), mono_family()
    for name in ("TkDefaultFont", "TkMenuFont", "TkHeadingFont", "TkTooltipFont"):
        try:
            tkfont.nametofont(name).configure(family=fam, size=11)
        except tk.TclError:
            pass
    try:
        tkfont.nametofont("TkTextFont").configure(family=mono, size=10)
    except tk.TclError:
        pass
    root.configure(background=BG)
    root.option_add("*TCombobox*Listbox.background", FIELD)
    root.option_add("*TCombobox*Listbox.selectBackground", ACCENT)
    root.option_add("*TCombobox*Listbox.font", (fam, 11))

    s = ttk.Style(root)
    s.theme_use("clam")
    s.configure(".", background=BG, foreground=TEXT, font=(fam, 11), bordercolor=BORDER,
                lightcolor=BG, darkcolor=BG, troughcolor=RULE, focuscolor=ACCENT,
                selectbackground=ACCENT, selectforeground="white")
    s.configure("TFrame", background=BG)
    s.configure("Card.TFrame", background=PANEL, relief="solid", borderwidth=1)
    s.configure("Inner.TFrame", background=PANEL)
    s.configure("Header.TFrame", background=HEADER_BG)
    s.configure("TLabel", background=BG, foreground=TEXT)
    s.configure("Card.TLabel", background=PANEL, foreground=TEXT)
    s.configure("Muted.TLabel", background=BG, foreground=MUTED, font=(fam, 10, "italic"))
    s.configure("CardMuted.TLabel", background=PANEL, foreground=MUTED, font=(fam, 10, "italic"))
    s.configure("Unit.TLabel", background=PANEL, foreground=MUTED, font=(mono, 9))
    s.configure("Section.TLabel", background=BG, foreground=MUTED, font=(mono, 9, "bold"))
    s.configure("Title.TLabel", background=HEADER_BG, foreground=HEADER_FG, font=(fam, 16, "bold"))
    s.configure("Subtitle.TLabel", background=HEADER_BG, foreground=HEADER_MUTED, font=(fam, 11, "italic"))
    s.configure("HeaderMono.TLabel", background=HEADER_BG, foreground=HEADER_MUTED, font=(mono, 9))
    s.configure("Status.TLabel", background=HEADER_BG, foreground=HEADER_FG, font=(mono, 9))
    s.configure("StatusMuted.TLabel", background=HEADER_BG, foreground=HEADER_MUTED, font=(mono, 9))
    s.configure("TileValue.TLabel", background=PANEL, foreground=TEXT, font=(mono, 13, "bold"))
    s.configure("TileName.TLabel", background=PANEL, foreground=MUTED, font=(fam, 10, "italic"))
    s.configure("Axis.TLabel", background=PANEL, foreground=MUTED, font=(fam, 10, "italic"))

    s.configure("TNotebook", background=BG, borderwidth=0, tabmargins=(0, 0, 0, 0))
    s.configure("TNotebook.Tab", background=BG, foreground=MUTED, padding=(6, 3), borderwidth=1,
                font=(fam, 10), bordercolor=BORDER, lightcolor=BG)
    s.map("TNotebook.Tab", background=[("selected", PANEL), ("active", ACCENT_SOFT)],
          foreground=[("selected", ACCENT), ("active", TEXT)],
          lightcolor=[("selected", ACCENT)], bordercolor=[("selected", BORDER)])

    for w in ("TEntry", "TCombobox", "TSpinbox"):
        s.configure(w, fieldbackground=FIELD, background=PANEL, foreground=TEXT, padding=(5, 2),
                    bordercolor=BORDER, lightcolor=FIELD, darkcolor=FIELD, arrowcolor=MUTED,
                    insertcolor=TEXT, arrowsize=10)
        s.map(w, bordercolor=[("focus", ACCENT)], lightcolor=[("focus", ACCENT)],
              fieldbackground=[("readonly", FIELD)])
    s.configure("TCheckbutton", background=PANEL, foreground=TEXT, indicatorbackground=FIELD,
                indicatorforeground=ACCENT, focuscolor=PANEL)
    s.map("TCheckbutton", indicatorbackground=[("selected", ACCENT_SOFT)], background=[("active", PANEL)])

    s.configure("TButton", background="#fbfbfc", foreground=TEXT, padding=(8, 4), borderwidth=1,
                bordercolor=BORDER, lightcolor="#ffffff", darkcolor="#e3e6ea", focuscolor="#fbfbfc")
    s.map("TButton", background=[("disabled", BG), ("pressed", ACCENT_SOFT), ("active", ACCENT_SOFT)],
          foreground=[("disabled", MUTED)], bordercolor=[("active", ACCENT)])
    s.configure("Accent.TButton", background=ACCENT, foreground="white", padding=(8, 8),
                font=(fam, 12, "bold"), bordercolor=ACCENT_DARK, lightcolor=ACCENT, darkcolor=ACCENT_DARK,
                focuscolor=ACCENT)
    s.map("Accent.TButton", background=[("disabled", "#9fb4cc"), ("pressed", ACCENT_DARK), ("active", ACCENT_DARK)],
          foreground=[("disabled", "#eef2f7")])
    s.configure("Small.TButton", padding=(4, 2))

    s.configure("Horizontal.TProgressbar", background=ACCENT, troughcolor=RULE, bordercolor=BORDER,
                lightcolor=ACCENT, darkcolor=ACCENT, thickness=5)
    s.configure("TPanedwindow", background=BG)
    s.configure("Sash", sashthickness=5, gripcount=0, background=BG)
    s.configure("Vertical.TScrollbar", background=PANEL, troughcolor=LOG_BG, bordercolor=LOG_BG,
                arrowcolor=MUTED, lightcolor=PANEL, darkcolor=PANEL)


def matplotlib_style() -> None:
    """Publication-style plots: boxed axes, inward ticks on all sides, minor ticks, Palatino math."""
    import matplotlib as mpl

    fam = font_family()
    rc = {
        "figure.facecolor": "#ffffff", "axes.facecolor": "#ffffff", "savefig.facecolor": "#ffffff",
        "axes.edgecolor": "#1b1b1b", "axes.linewidth": 0.8, "axes.labelcolor": "#1b1b1b",
        "axes.titlecolor": "#1b1b1b", "axes.titlesize": 11, "axes.titleweight": "normal",
        "axes.labelsize": 10, "text.color": "#1b1b1b",
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "xtick.color": "#1b1b1b", "ytick.color": "#1b1b1b", "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "xtick.major.size": 4, "ytick.major.size": 4, "xtick.minor.size": 2, "ytick.minor.size": 2,
        "axes.grid": True, "grid.color": "#d9dde2", "grid.linestyle": ":", "grid.linewidth": 0.6,
        "axes.prop_cycle": mpl.cycler(color=["#1d5fa6", "#d1495b", "#2a9d8f", "#e9a03b", "#6a4c93"]),
        "font.family": "serif", "font.serif": [fam] + SERIF_CANDIDATES,
        "mathtext.fontset": "custom", "mathtext.rm": fam, "mathtext.it": f"{fam}:italic",
        "legend.frameon": True, "legend.edgecolor": "#1b1b1b", "legend.fancybox": False,
        "legend.fontsize": 9, "image.cmap": "viridis",
    }
    for k, v in rc.items():
        if k in mpl.rcParams:
            mpl.rcParams[k] = v
    for ax in "xyz":
        key = f"axes3d.{ax}axis.panecolor"
        if key in mpl.rcParams:
            mpl.rcParams[key] = (0.985, 0.985, 0.99, 1.0)


def style_toolbar(toolbar) -> None:
    """Blend matplotlib's Tk toolbar into the panel background."""
    try:
        toolbar.configure(background=PANEL)
        for child in toolbar.winfo_children():
            try:
                child.configure(background=PANEL)
            except tk.TclError:
                pass
    except tk.TclError:
        pass
