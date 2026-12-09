"""Tkinter interface: edit settings, preview the crown, run, and inspect the result.

Start with ``python gui.py`` or ``python -m rootgen gui``. Uses only the
standard library (tkinter) plus matplotlib, so nothing extra to install.
"""
from __future__ import annotations

import ast
import os
import queue
import re
import subprocess
import sys
import threading
import traceback
from dataclasses import fields
from pathlib import Path
from tkinter import filedialog, messagebox
import tkinter as tk
from tkinter import ttk

from . import theme
from .config import CROWN_TYPES, RootConfig

# Heavy libraries (NumPy, matplotlib, SciPy, numba) are loaded in a background
# thread after the window is shown, so the interface appears immediately.
np = plotting = Figure = FigureCanvasTkAgg = NavigationToolbar2Tk = None


def _load_libraries():
    """Import the heavy modules and warm up compiled code. Returns a status line."""
    global np, plotting, Figure, FigureCanvasTkAgg, NavigationToolbar2Tk
    import matplotlib
    matplotlib.use("TkAgg")
    import numpy
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg as _C, NavigationToolbar2Tk as _T
    from matplotlib.figure import Figure as _F
    from . import plotting as _p
    np, plotting, Figure, FigureCanvasTkAgg, NavigationToolbar2Tk = numpy, _p, _F, _C, _T
    theme.matplotlib_style()

    from . import analysis, pipeline, voxelize  # noqa: F401
    # warm-up: compile/trace the voxelizer and skan once on a tiny domain
    m = numpy.zeros((8, 8, 8), numpy.uint8)
    voxelize.draw_line(m, (1, 1, 1), (6, 5, 4), 2)
    skan_ok, skan_msg = analysis.skan_status()
    if skan_ok:
        analysis.branching_summary(m, (1.0, 1.0, 1.0))
    if voxelize.HAVE_NUMBA:
        return "Ready (fast mode: numba)."
    msg = "Ready (numba could not be loaded, using the NumPy fallback"
    msg += "; branch summary disabled)." if not skan_ok else ")."
    if voxelize.NUMBA_ERROR:
        msg += f"\n  reason: {voxelize.NUMBA_ERROR}"
    return msg

PREVIEW_TAB = "Crown in domain"
# settings that change the crown preview (all crown fields are added automatically)
PREVIEW_INPUTS = {"crown_type", "n_points", "seed", "domain_size", "root_start", "root_end",
                  "radius_of_influence", "kill_distance", "step_size", "grav_alpha", "horizontal_forcing",
                  "k_grav", "k_horizontal"}

GROUPS = ["Geometry", "Colonization", "Crown", "Taproot", "Output", "Other"]
GUI_HIDDEN = {"show_crown", "show_report", "show_result", "show_angles", "show_branching"}


XYZ, MINMAX = ("x", "y", "z"), ("min", "max")
PARTS = {
    "root_start": XYZ, "root_end": XYZ, "domain_size": XYZ, "domain_pixels": XYZ,
    "ell_mean": XYZ, "ell_t": XYZ, "sph_center": XYZ,
    "cyl_z_range": MINMAX, "cub_x_range": MINMAX, "cub_y_range": MINMAX, "cub_z_range": MINMAX,
    "cone_z_range": ("top", "bottom"), "taproot_max_dev": ("x", "y"),
    "ell_cov": ("var x", "var y", "var z"),  # diagonal of the covariance matrix
}
UNITS = {
    "root_start": "mm", "root_end": "mm", "root_thickness": "vox", "min_branch_thickness": "vox",
    "max_branch_thickness": "vox", "domain_size": "mm", "domain_pixels": "vox", "buffer_layer": "vox",
    "radius_of_influence": "mm", "kill_distance": "mm", "step_size": "mm", "grav_alpha": "—",
    "horizontal_forcing": "—", "k_grav": "—", "k_horizontal": "—", "n_iterations": "—", "n_points": "—",
    "cyl_z_range": "mm", "cyl_r_inner": "mm", "cyl_r_outer": "mm", "ell_mean": "mm", "ell_cov": "mm²",
    "ell_t": "—", "ell_r": "mm", "cub_x_range": "mm", "cub_y_range": "mm", "cub_z_range": "mm",
    "cone_z_range": "mm", "cone_r_top": "mm", "cone_r_bottom": "mm", "sph_center": "mm",
    "sph_r_inner": "mm", "sph_r_outer": "mm", "lay_radius": "mm", "lay_depth": "mm", "lay_sd": "mm",
    "taproot_max_dev": "vox", "taproot_divisions": "—", "taproot_slope": "vox/vox",
    "volume_threshold": "vox", "seed": "—",
}
INT_SPIN = {"n_iterations": (1, 100000, 10), "n_points": (1, 1000000, 10), "buffer_layer": (0, 10000, 1),
            "taproot_divisions": (2, 1000, 1)}


def _clean_label(text):
    return re.sub(r"\s*\((voxels|real units)\)$", "", re.sub(r"\s*\[[^\]]*\]$", "", text))


def _number(text, label):
    try:
        val = ast.literal_eval(str(text).strip())
    except (ValueError, SyntaxError):
        raise ValueError(f"'{label}': '{text}' is not a number") from None
    if isinstance(val, bool) or not isinstance(val, (int, float)):
        raise ValueError(f"'{label}': '{text}' is not a number")
    return val


class Field:
    """One editable setting: checkbox, drop-down, number box, or a row of x/y/z (min/max) boxes."""

    def __init__(self, parent, f, row):
        self.f = f
        self.name = f.name
        meta = f.metadata
        self.title = _clean_label(meta["label"])
        self.label = ttk.Label(parent, text=self.title, style="Card.TLabel")
        self.label.grid(row=row, column=0, sticky="w", padx=(2, 10), pady=3)
        default = f.default if not callable(f.default_factory) else f.default_factory()
        self.kind = type(default)
        self.parts = PARTS.get(self.name)
        self.vars = []
        self._cov = None
        if self.kind is bool:
            self.var = tk.BooleanVar(value=default)
            self.widget = ttk.Checkbutton(parent, variable=self.var, style="TCheckbutton")
        elif self.name == "crown_type":
            self.var = tk.StringVar()
            self.widget = ttk.Combobox(parent, textvariable=self.var, values=list(CROWN_TYPES.values()),
                                       state="readonly", width=18)
        elif "choices" in meta:
            self.var = tk.StringVar(value=str(default))
            self.widget = ttk.Combobox(parent, textvariable=self.var, values=meta["choices"], state="readonly",
                                       width=12)
        elif self.parts:
            self.widget = ttk.Frame(parent, style="Inner.TFrame")
            for i, part in enumerate(self.parts):
                ttk.Label(self.widget, text=part, style="Axis.TLabel").grid(row=0, column=2 * i,
                                                                            padx=(0 if i == 0 else 8, 3))
                v = tk.StringVar()
                ttk.Entry(self.widget, textvariable=v, width=5 if len(self.parts) == 3 else 8,
                          justify="right", font=(theme.mono_family(), 10)).grid(row=0, column=2 * i + 1, sticky="we")
                self.widget.columnconfigure(2 * i + 1, weight=1)
                self.vars.append(v)
            self.var = None
        elif self.name in INT_SPIN:
            lo, hi, inc = INT_SPIN[self.name]
            self.var = tk.StringVar(value=str(default))
            self.widget = ttk.Spinbox(parent, textvariable=self.var, from_=lo, to=hi, increment=inc, width=10,
                                      font=(theme.mono_family(), 10))
        else:
            self.var = tk.StringVar(value=str(default))
            self.widget = ttk.Entry(parent, textvariable=self.var, width=12,
                                    font=(theme.mono_family(), 10) if self.kind in (int, float) else None)
        self.widget.grid(row=row, column=1, sticky="we", padx=(0, 4), pady=3)
        self.unit = None
        if self.name in UNITS:
            self.unit = ttk.Label(parent, text=UNITS[self.name], style="Unit.TLabel", width=7)
            self.unit.grid(row=row, column=2, sticky="w", padx=(2, 0))
        self.extra = None
        if meta.get("help"):
            for w in (self.label, self.widget):
                _Tooltip(w, meta["help"])

    def get(self):
        if self.kind is bool:
            return bool(self.var.get())
        if self.name == "crown_type":
            return {v: k for k, v in CROWN_TYPES.items()}[self.var.get()]
        if self.kind is str:
            return self.var.get()
        if self.parts:
            vals = [_number(v.get(), f"{self.title} ({p})") for v, p in zip(self.vars, self.parts)]
            if self.name == "ell_cov":
                cov = [row[:] for row in self._cov]
                for i, d in enumerate(vals):
                    cov[i][i] = d
                return cov
            return vals
        val = _number(self.var.get(), self.title)
        if self.kind is int and isinstance(val, float) and val.is_integer():
            val = int(val)
        return val

    def set(self, v):
        if self.kind is bool:
            self.var.set(bool(v))
        elif self.name == "crown_type":
            self.var.set(CROWN_TYPES.get(v, v))
        elif self.parts:
            if self.name == "ell_cov":
                self._cov = [list(r) for r in v]
                v = [v[i][i] for i in range(3)]
            for var, x in zip(self.vars, v):
                var.set(str(x))
        else:
            self.var.set(str(v))

    def on_change(self, callback):
        """Call ``callback()`` whenever the user edits this setting."""
        for v in (self.vars or [self.var]):
            v.trace_add("write", lambda *_: callback())

    def show(self, visible):
        for w in (self.label, self.widget) + tuple(x for x in (self.extra, self.unit) if x):
            (w.grid if visible else w.grid_remove)()


class _Tooltip:
    def __init__(self, widget, text):
        self.widget, self.text, self.tip = widget, text, None
        widget.bind("<Enter>", self.show)
        widget.bind("<Leave>", self.hide)

    def show(self, _):
        if self.tip:
            return
        x, y = self.widget.winfo_rootx() + 20, self.widget.winfo_rooty() + self.widget.winfo_height() + 2
        self.tip = tk.Toplevel(self.widget)
        self.tip.wm_overrideredirect(True)
        self.tip.wm_geometry(f"+{x}+{y}")
        tk.Label(self.tip, text=self.text, background=theme.TEXT, foreground=theme.CARD,
                 padx=8, pady=5, wraplength=320, justify="left",
                 font=(theme.font_family(), 9)).pack()

    def hide(self, _):
        if self.tip:
            self.tip.destroy()
            self.tip = None


def _size(n_bytes):
    for unit in ("B", "KB", "MB", "GB"):
        if n_bytes < 1000 or unit == "GB":
            return f"{n_bytes:.0f} {unit}" if unit == "B" else f"{n_bytes:.1f} {unit}"
        n_bytes /= 1000


def _fit_figure(fig, canvas, event, ref=(900, 560)):
    """Shrink fonts and lines with the plot area: below ~900×600 px the figure is drawn at a
    lower dpi, so text keeps its proportion instead of piling up. HiDPI screens are handled by
    matplotlib's device pixel ratio, which this multiplies."""
    w, h = event.width, event.height
    if w < 20 or h < 20:
        return
    ratio = getattr(canvas, "device_pixel_ratio", 1) or 1
    scale = max(0.7, min(1.0, w / (ref[0] * ratio), h / (ref[1] * ratio)))
    dpi = getattr(fig, "_original_dpi", 100) * ratio * scale
    if abs(fig.dpi - dpi) > 0.5:
        fig.set_dpi(dpi)
    fig.set_size_inches(w / dpi, h / dpi, forward=False)
    canvas.draw_idle()


def _reflow(parent, widgets, columns_for_width, padx=0, pady=0):
    """Grid ``widgets`` in as many columns as ``columns_for_width(width)`` says, re-done on resize."""
    state = {"cols": None}

    def layout(cols):
        if cols == state["cols"]:
            return
        state["cols"] = cols
        for c in range(6):
            parent.columnconfigure(c, weight=1 if c < cols else 0, uniform="reflow" if c < cols else "")
        for i, w in enumerate(widgets):
            w.grid(row=i // cols, column=i % cols, sticky="nsew", padx=padx, pady=pady)

    layout(columns_for_width(10_000))
    parent.bind("<Configure>", lambda e: layout(columns_for_width(e.width)), add="+")


class _ScrollFrame(ttk.Frame):
    """A frame whose content scrolls vertically when the window is too short for it."""

    def __init__(self, parent):
        super().__init__(parent, style="Inner.TFrame")
        self.canvas = tk.Canvas(self, background=theme.PANEL, highlightthickness=0, borderwidth=0)
        self.bar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas, padding=(12, 10), style="Inner.TFrame")
        self._win = self.canvas.create_window(0, 0, window=self.inner, anchor="nw")
        self.canvas.configure(yscrollcommand=self.bar.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        self.inner.bind("<Configure>", lambda e: self._update())
        self.canvas.bind("<Configure>", lambda e: self._update())
        # mouse wheel scrolls the tab under the pointer
        self.bind_all("<MouseWheel>", self._wheel, add="+")
        self.bind_all("<Button-4>", self._wheel, add="+")
        self.bind_all("<Button-5>", self._wheel, add="+")

    def _update(self):
        self.canvas.itemconfigure(self._win, width=self.canvas.winfo_width())
        need = self.inner.winfo_reqheight() > self.canvas.winfo_height() + 1
        if need and not self.bar.winfo_ismapped():
            self.bar.pack(side="right", fill="y", before=self.canvas)
        elif not need and self.bar.winfo_ismapped():
            self.bar.pack_forget()
            self.canvas.yview_moveto(0)
        self.canvas.configure(scrollregion=(0, 0, self.canvas.winfo_width(), self.inner.winfo_reqheight()))

    def _wheel(self, event):
        if not self.bar.winfo_ismapped() or not self.winfo_ismapped():
            return
        w = self.winfo_containing(event.x_root, event.y_root)
        while w is not None and w is not self:
            w = w.master
        if w is None:
            return
        if isinstance(event.widget, (ttk.Combobox, ttk.Spinbox)):
            return  # these use the wheel themselves
        step = -1 if (getattr(event, "num", 0) == 4 or event.delta > 0) else 1
        self.canvas.yview_scroll(step, "units")


class App(tk.Tk):
    def __init__(self, cfg: RootConfig | None = None):
        super().__init__()
        self.title("Root generator")
        # size in "96-dpi pixels" times the screen scaling, but never bigger than the screen
        self.ui_scale = max(1.0, self.winfo_fpixels("1i") / 96.0)
        sw, sh = self.winfo_screenwidth(), self.winfo_screenheight()
        w, h = min(int(1360 * self.ui_scale), int(sw * 0.92)), min(int(860 * self.ui_scale), int(sh * 0.88))
        self.geometry(f"{w}x{h}")
        self.minsize(min(int(1000 * self.ui_scale), w), min(int(600 * self.ui_scale), h))
        theme.apply(self)
        self.q: queue.Queue = queue.Queue()
        self.worker = None
        self.result = None
        self.fields: dict[str, Field] = {}
        self.ask_save = tk.BooleanVar(value=True)  # offer the save dialog after each run

        header = ttk.Frame(self, padding=(16, 9, 16, 9), style="Header.TFrame")
        header.pack(fill="x")
        ttk.Label(header, text="RootGen", style="Title.TLabel").pack(side="left")
        from . import __version__
        ttk.Label(header, text=f"v{__version__}", style="HeaderMono.TLabel").pack(side="right", pady=(4, 0))

        statusbar = ttk.Frame(self, padding=(12, 4), style="Header.TFrame")
        statusbar.pack(side="bottom", fill="x")
        # right part first, so a long message on the left is cut instead of covering it
        self.status_right = ttk.Label(statusbar, text="", style="StatusMuted.TLabel")
        self.status_right.pack(side="right")
        self.status = ttk.Label(statusbar, text="Ready", style="Status.TLabel")
        self.status.pack(side="left", fill="x", expand=True)

        paned = ttk.PanedWindow(self, orient="horizontal")
        paned.pack(fill="both", expand=True, padx=10, pady=(8, 8))
        left = ttk.Frame(paned, padding=(6, 0, 10, 0))
        right = ttk.Frame(paned, padding=(10, 0, 6, 0))
        paned.add(left, weight=1)
        paned.add(right, weight=3)
        self._paned = paned

        self._build_settings(left)
        self._build_buttons(left)
        self._build_output(right)
        self.load_config(cfg or RootConfig())
        self.after_idle(self._initial_layout)
        self._set_busy(True, "Loading libraries… (first start can take a while)")
        threading.Thread(target=self._load, daemon=True).start()
        self.after(100, self._poll)

    def _initial_layout(self):
        """Keep the splits proportional when the window is resized, maximized or restored.

        Tk would otherwise hand all extra space to one side (and start from the requested
        sizes). Dragging a divider sets the new proportion.
        """
        s = self.ui_scale
        self._split = {"h": None, "v": 0.82}

        def left_width(w):
            if self._split["h"] is not None:
                return int(w * self._split["h"])
            return int(max(480 * s, min(0.37 * w, 580 * s)))

        def fit_h(_e=None):
            w = self._paned.winfo_width()
            if w > 1:
                self._paned.sashpos(0, min(left_width(w), w - int(300 * s)))

        def fit_v(_e=None):
            h = self._vpan.winfo_height()
            if h > 1:
                self._vpan.sashpos(0, int(h * self._split["v"]))

        def dragged_h(_e):
            w = self._paned.winfo_width()
            self._split["h"] = self._paned.sashpos(0) / max(w, 1)

        def dragged_v(_e):
            self._split["v"] = min(0.92, max(0.3, self._vpan.sashpos(0) / max(self._vpan.winfo_height(), 1)))

        self._paned.bind("<Configure>", fit_h, add="+")
        self._vpan.bind("<Configure>", fit_v, add="+")
        self._paned.bind("<ButtonRelease-1>", dragged_h, add="+")
        self._vpan.bind("<ButtonRelease-1>", dragged_v, add="+")
        fit_h(); fit_v()

    def _load(self):
        try:
            self.q.put(("loaded", _load_libraries()))
        except Exception as e:  # noqa: BLE001
            self.q.put(("loadfail", e, traceback.format_exc()))

    def _make_canvases(self):
        self._loading.destroy()
        for name, fr in self._plot_frames.items():
            fig = Figure(figsize=(6, 5), dpi=100)
            if name == PREVIEW_TAB:
                # 3D view and the side/top views on separate canvases: rotating the 3D view
                # then redraws only the 3D view (about 6x less work per frame).
                holder = ttk.Frame(fr, style="Inner.TFrame")
                canvas = FigureCanvasTkAgg(fig, master=holder)
                fig2d = Figure(figsize=(3, 5), dpi=100)
                canvas2d = FigureCanvasTkAgg(fig2d, master=holder)
                for c, f, col, weight, ref in ((canvas, fig, 0, 62, (600, 560)), (canvas2d, fig2d, 1, 38, (330, 560))):
                    w = c.get_tk_widget()
                    w.configure(background=theme.CARD, highlightthickness=0, width=10, height=10)
                    w.grid(row=0, column=col, sticky="nsew")
                    holder.columnconfigure(col, weight=weight, uniform="preview")
                    w.bind("<Configure>", lambda e, f=f, c=c, r=ref: _fit_figure(f, c, e, r), add="+")
                holder.rowconfigure(0, weight=1)
                self.preview2d = (fig2d, canvas2d)
            else:
                canvas = FigureCanvasTkAgg(fig, master=fr)
            tb = NavigationToolbar2Tk(canvas, fr, pack_toolbar=False)
            tb.update()
            theme.style_toolbar(tb)
            tb.pack(side="bottom", fill="x")
            if name == PREVIEW_TAB:
                holder.pack(fill="both", expand=True)
            else:
                canvas.get_tk_widget().configure(background=theme.CARD, highlightthickness=0)
                canvas.get_tk_widget().pack(fill="both", expand=True)
                canvas.get_tk_widget().bind("<Configure>", lambda e, f=fig, c=canvas: _fit_figure(f, c, e), add="+")
            self.figs[name] = (fig, canvas)
            # Fast interaction: hide ticks, labels and grid while the mouse is dragging, so each
            # frame of a rotation/pan only redraws the data (2-3x fewer milliseconds per frame).
            canvas.mpl_connect("button_press_event", lambda e, f=fig, c=canvas: self._drag(f, True, c))
            canvas.mpl_connect("button_release_event", lambda e, f=fig, c=canvas: self._drag(f, False, c))

    def _drag(self, fig, start, canvas=None):
        """Light drawing while the mouse is held down: fewer points, no axis text."""
        plotting.set_drag_mode(fig, start)
        if canvas is not None:
            canvas.draw_idle()

    def on_browser_3d(self):
        res = self.result
        if res is None:
            messagebox.showinfo("No result yet", "Generate a root first.")
            return
        import tempfile
        import webbrowser

        path = Path(tempfile.gettempdir()) / f"rootgen_{res.cfg.file_name}_3d.html"
        plotting.write_interactive_html(path, res)
        webbrowser.open(path.as_uri())
        self.log(f"Opened 3D view in the browser ({path})")

    def read_config_quiet(self):
        try:
            return self.read_config()
        except Exception:  # noqa: BLE001
            return None

    def _update_status_right(self, cfg, runtime=None):
        from . import analysis, voxelize

        parts = [f"numba {'ON' if voxelize.HAVE_NUMBA else 'OFF'}",
                 f"skan {'ON' if analysis.skan_status()[0] else 'OFF'}"]
        if cfg is not None:
            px = cfg.domain_pixels
            d = [a / b for a, b in zip(cfg.domain_size, px)]
            parts.append(f"grid {px[0]}×{px[1]}×{px[2]}")
            parts.append(f"Δ {d[0]:.4g}×{d[1]:.4g}×{d[2]:.4g} mm")
        if runtime is not None:
            parts.append(f"t {runtime:.2f} s")
        self.status_right.configure(text="  │  ".join(parts))

    def _set_busy(self, busy, text=None):
        for b in (self.run_btn, self.preview_btn):
            b.configure(state="disabled" if busy else "normal")
        if text:
            self.status.configure(text=text)

    # ---------------------------------------------------------------- layout
    def _build_settings(self, parent):
        ttk.Label(parent, text="PARAMETERS", style="Section.TLabel").pack(anchor="w", pady=(0, 3))
        nb = ttk.Notebook(parent)
        nb.pack(fill="both", expand=True)
        frames = {}
        for g in GROUPS:
            sf = _ScrollFrame(nb)
            fr = sf.inner
            fr.columnconfigure(1, weight=1)
            nb.add(sf, text=g)
            frames[g] = fr
        rows = {g: 0 for g in GROUPS}
        for f in fields(RootConfig):
            if f.name in GUI_HIDDEN:
                continue
            g = f.metadata["group"]
            self.fields[f.name] = Field(frames[g], f, rows[g])
            rows[g] += 1
        # folder picker next to output_dir
        out = self.fields["output_dir"]
        out.extra = ttk.Button(frames["Output"], text="Browse", style="Small.TButton", command=self._pick_folder)
        out.extra.grid(row=0, column=2, padx=(4, 0))
        self.fields["crown_type"].widget.bind("<<ComboboxSelected>>", lambda e: self._crown_changed())
        self._preview_job = None
        self._preview_view = None
        for f in fields(RootConfig):
            if f.name in self.fields and (f.name in PREVIEW_INPUTS or f.metadata.get("crown")):
                self.fields[f.name].on_change(self._schedule_preview)
        for g, fr in frames.items():
            ttk.Label(fr, text="Hover over a setting for an explanation." if g != "Crown"
                      else ("Only the settings of the chosen shape are shown. The 'Crown in domain' plot "
                            "updates as you type, so you can see how the crown fits the domain."),
                      style="CardMuted.TLabel", wraplength=360).grid(
                row=rows[g] + 1, column=0, columnspan=3, sticky="w", padx=4, pady=(14, 0))

    def _build_buttons(self, parent):
        ttk.Label(parent, text="ACTIONS", style="Section.TLabel").pack(anchor="w", pady=(10, 3))
        bar = ttk.Frame(parent)
        bar.pack(fill="x")
        buttons = []
        for text, cmd in [
            ("Load config…", self.on_load), ("Save config…", self.on_save), ("Defaults", self.on_defaults),
            ("Preview crown", self.on_preview), ("Output folder", self.on_open_folder),
            ("3D in browser", self.on_browser_3d),
        ]:
            b = ttk.Button(bar, text=text, command=cmd, width=1)  # width from the grid, not the text
            buttons.append(b)
            if text == "Preview crown":
                self.preview_btn = b
        _reflow(bar, buttons, lambda w: 3 if w >= 430 * self.ui_scale else 2, padx=2, pady=2)
        runrow = ttk.Frame(parent)
        runrow.pack(fill="x", pady=(8, 6), padx=2)
        self.save_btn = ttk.Button(runrow, text="Save results…", command=self.on_save_results, state="disabled")
        self.save_btn.pack(side="right", fill="y", padx=(6, 0))
        _Tooltip(self.save_btn, "Write the last result to files (.h5, .txt matrix, settings). "
                                "Runs do not save anything unless you tick the save options in the Output tab.")
        self.run_btn = ttk.Button(runrow, text="▶  RUN SIMULATION", style="Accent.TButton", command=self.on_run)
        self.run_btn.pack(side="left", fill="x", expand=True)
        self.progress = ttk.Progressbar(parent, mode="determinate", style="Horizontal.TProgressbar")
        self.progress.pack(fill="x", padx=3)

    def _build_output(self, parent):
        # result tiles
        ttk.Label(parent, text="RESULTS", style="Section.TLabel").pack(anchor="w", pady=(0, 3))
        tiles = ttk.Frame(parent)
        tiles.pack(fill="x", pady=(0, 8))
        self.tiles = {}
        cards = []
        for key, name in [("vol", "V  volume [vox]"), ("surf", "A  surface [vox]"),
                          ("ratio", "A / V  [–]"), ("phi", "φ  solid fraction"),
                          ("nodes", "N  nodes"), ("branches", "B  branches")]:
            card = ttk.Frame(tiles, style="Card.TFrame", padding=(9, 5))
            val = ttk.Label(card, text="–", style="TileValue.TLabel")
            val.pack(anchor="w")
            ttk.Label(card, text=name, style="TileName.TLabel").pack(anchor="w")
            self.tiles[key] = val
            cards.append(card)
        _reflow(tiles, cards, lambda w: 6 if w >= 880 * self.ui_scale else 3, padx=(0, 5), pady=(0, 5))

        ttk.Label(parent, text="VISUALISATION", style="Section.TLabel").pack(anchor="w", pady=(0, 3))
        vpan = ttk.PanedWindow(parent, orient="vertical")
        vpan.pack(fill="both", expand=True)
        self._vpan = vpan
        self.plots = ttk.Notebook(vpan)
        vpan.add(self.plots, weight=5)
        self.figs = {}
        self._plot_frames = {}
        for name in (PREVIEW_TAB, "Skeleton 3D", "Projections", "Voxels 3D", "Angles", "Branches"):
            fr = ttk.Frame(self.plots, style="Inner.TFrame")
            self.plots.add(fr, text=name)
            self._plot_frames[name] = fr
        # toggles for the growth-parameter overlays of the crown preview
        opts = ttk.Frame(self._plot_frames[PREVIEW_TAB], style="Inner.TFrame", padding=(8, 4, 8, 0))
        opts.pack(side="top", fill="x")
        ttk.Label(opts, text="Show:", style="CardMuted.TLabel").pack(side="left", padx=(0, 6))
        self.show_influence = tk.BooleanVar(value=True)
        self.show_kill_step = tk.BooleanVar(value=True)
        for text, var, tip in [
            ("influence radius", self.show_influence,
             "Sphere around the start node (origin), where growth begins. Only attraction points inside it "
             "pull on a node. The 2D views shade it."),
            ("kill distance, step D", self.show_kill_step,
             "Purple rings in the 2D views: a point is removed once a node comes this close. "
             "Red segment: the first growth step, length D, in the direction gravitropism and "
             "horizontal forcing send it (random part averaged)."),
        ]:
            cb = ttk.Checkbutton(opts, text=text, variable=var, style="TCheckbutton")
            cb.pack(side="left", padx=(0, 12))
            _Tooltip(cb, tip)
            var.trace_add("write", lambda *_: self._toggle_overlays())
        self._loading = ttk.Label(self._plot_frames[PREVIEW_TAB], text="Loading plotting libraries…",
                                  style="CardMuted.TLabel")
        self._loading.pack(expand=True)
        self.plots.bind("<<NotebookTabChanged>>", lambda e: self._lazy_plot())
        logf = ttk.Frame(vpan, padding=(0, 8, 0, 0))
        ttk.Label(logf, text="CONSOLE", style="Section.TLabel").pack(anchor="w", pady=(0, 3))
        vpan.add(logf, weight=1)
        self.log_text = tk.Text(logf, height=6, wrap="word", font=(theme.mono_family(), 9),
                                selectbackground=theme.ACCENT,
                                background=theme.LOG_BG, foreground=theme.LOG_FG, insertbackground=theme.LOG_FG,
                                relief="flat", borderwidth=0, padx=10, pady=8, highlightthickness=0)
        sb = ttk.Scrollbar(logf, command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=sb.set, state="disabled")
        sb.pack(side="right", fill="y")
        self.log_text.pack(fill="both", expand=True)
        self._drawn = set()

    # ---------------------------------------------------------------- config
    def load_config(self, cfg: RootConfig):
        for name, fld in self.fields.items():
            fld.set(getattr(cfg, name))
        self._hidden_values = {n: getattr(cfg, n) for n in GUI_HIDDEN}
        self._crown_visibility()

    def read_config(self) -> RootConfig:
        values = {name: fld.get() for name, fld in self.fields.items()}
        values.update(getattr(self, "_hidden_values", {}))
        cfg = RootConfig(**values)
        cfg.validate()
        return cfg

    def _crown_changed(self):
        self._crown_visibility()
        self._schedule_preview()

    def _crown_visibility(self):
        ct = self.fields["crown_type"].get()
        for f in fields(RootConfig):
            crown = f.metadata.get("crown")
            if crown and f.name in self.fields:
                self.fields[f.name].show(crown == ct)

    def _pick_folder(self):
        d = filedialog.askdirectory(initialdir=self.fields["output_dir"].var.get() or ".")
        if d:
            self.fields["output_dir"].var.set(d)

    def _cfg_or_error(self):
        try:
            return self.read_config()
        except Exception as e:  # noqa: BLE001 - show any validation problem to the user
            messagebox.showerror("Invalid setting", str(e))
            return None

    # --------------------------------------------------------------- actions
    def on_load(self):
        path = filedialog.askopenfilename(filetypes=[("Config", "*.json *.py"), ("All", "*.*")])
        if not path:
            return
        try:
            cfg = RootConfig.from_legacy_py(path) if path.endswith(".py") else RootConfig.load_json(path)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("Could not load config", str(e))
            return
        self.load_config(cfg)
        self.log(f"Loaded {path}")

    def on_save(self):
        cfg = self._cfg_or_error()
        if not cfg:
            return
        path = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("JSON", "*.json")])
        if path:
            cfg.save_json(path)
            self.log(f"Saved config to {path}")

    def on_defaults(self):
        self.load_config(RootConfig())
        self.log("Settings reset to defaults")

    def on_preview(self):
        """Button: draw the crown in the domain now, show that tab and log how it fits."""
        cfg = self._cfg_or_error()
        if not cfg:
            return
        info = self._draw_preview(cfg)
        self.plots.select(self._plot_frames[PREVIEW_TAB])
        if info:
            gp = info["growth"]
            lines = [f"Preview: {info['title']}", f"  {info['summary']}", f"  outline: {info['note']}",
                     f"  growth starts at the origin; {gp['n_in_range']} of {gp['n_points']} points lie within "
                     f"the radius of influence ({cfg.radius_of_influence:g} mm)"
                     + (", which covers the whole view" if info["covers_view"] else ""),
                     f"  gravitropism {cfg.grav_alpha:g} tilts a sideways pull about {gp['gravity_tilt_deg']:.0f}° "
                     f"downward at the surface"]
            lines += [f"  note: {w}" for w in gp["warnings"]]
            self.log("\n".join(lines))

    def _schedule_preview(self):
        """Redraw the crown preview shortly after the last edit (so typing stays smooth)."""
        if self._preview_job is not None:
            self.after_cancel(self._preview_job)
        self._preview_job = self.after(300, self._live_preview)

    def _live_preview(self):
        self._preview_job = None
        if plotting is None or PREVIEW_TAB not in self.figs:
            return  # libraries still loading; drawn once they are ready
        try:
            cfg = self.read_config()
        except Exception as e:  # noqa: BLE001 - half-typed values are normal while editing
            self.status.configure(text=f"Crown preview paused: {e}")
            return
        self._draw_preview(cfg)

    def _draw_preview(self, cfg):
        from .crown import sample_crown

        fig, canvas = self.figs[PREVIEW_TAB]
        try:
            pts = sample_crown(cfg, np.random.RandomState(cfg.seed))
            old = self._preview_view
            info = plotting.plot_crown_preview(fig, pts, cfg, view=old,
                                               show_influence=self.show_influence.get(),
                                               show_kill_step=self.show_kill_step.get(),
                                               fig2d=self.preview2d[0])
        except Exception as e:  # noqa: BLE001
            self.status.configure(text=f"Crown preview failed: {e}")
            return None
        self._preview_ax = info["ax3d"]
        self._preview_info = info
        self._overlay_state_drawn = (bool(self.show_influence.get()), bool(self.show_kill_step.get()))
        # remember the user's rotation so live updates do not reset it
        if not getattr(self, "_view_hooked", False):
            canvas.mpl_connect("button_release_event", self._remember_view)
            self._setup_overlay_cache()
            self._view_hooked = True
        canvas.draw_idle()
        self.preview2d[1].draw_idle()
        self._preview_status(info)
        return info

    def _preview_status(self, info):
        if self.worker is not None and self.worker.is_alive():
            return  # the run owns the status bar
        warn = info["growth"]["warnings"]
        c, d, gp = info["crown_extent"], info["domain_extent"], info["growth"]
        pct = " × ".join(f"{100 * a / b:.0f}%" if b else "–" for a, b in zip(c, d))
        text = f"{info['title']}  ·  crown = {pct} of domain"
        if self.show_influence.get():
            text += f"  ·  {gp['n_in_range']}/{gp['n_points']} in influence radius"
        if warn:
            text += f"  ·  ⚠ {warn[0]}"
        self.status.configure(text=text)

    # ---- instant overlay switches -------------------------------------------------
    # Redrawing the preview figure takes 0.1-0.3 s at full-screen size. The overlays are
    # always drawn and only hidden, and each combination of the two switches is rendered
    # once in the background (when the window is idle) and kept as a bitmap. Flipping a
    # switch then just copies that bitmap to the screen. Any other redraw (new
    # parameters, rotation, resize) starts a new "generation" and drops the bitmaps.

    def _overlay_state(self):
        return (bool(self.show_influence.get()), bool(self.show_kill_step.get()))

    def _preview_canvases(self):
        return [self.figs[PREVIEW_TAB][1], self.preview2d[1]]

    def _setup_overlay_cache(self):
        self._ov = {}
        self._ov_job = None
        self._overlay_state_drawn = self._overlay_state()
        for canvas in self._preview_canvases():
            st = self._ov[canvas] = {"cache": {}, "toggle": False, "mouse": False}
            canvas.mpl_connect("draw_event", lambda e, c=canvas: self._on_preview_draw(c))
            canvas.mpl_connect("button_press_event", lambda e, st=st: st.__setitem__("mouse", True))
            canvas.mpl_connect("button_release_event", lambda e, st=st: st.__setitem__("mouse", False))

    def _buffer(self, canvas):
        return np.asarray(canvas.get_renderer().buffer_rgba())

    def _on_preview_draw(self, canvas):
        st = self._ov[canvas]
        if st["mouse"]:  # frames drawn while dragging are not worth keeping
            st["cache"].clear()
            return
        if not st["toggle"]:  # a real change: old bitmaps are stale
            st["cache"].clear()
            self._schedule_prerender()
        st["toggle"] = False
        st["cache"][self._overlay_state_drawn] = self._buffer(canvas).copy()

    def _schedule_prerender(self):
        if self._ov_job is not None:
            self.after_cancel(self._ov_job)
        self._ov_job = self.after(500, self._prerender_overlays)

    def _prerender_overlays(self):
        """Render the other switch combinations off-screen, then restore the visible one."""
        self._ov_job = None
        info = getattr(self, "_preview_info", None)
        if info is None or any(st["mouse"] for st in self._ov.values()):
            return
        from matplotlib.backends.backend_agg import FigureCanvasAgg

        shown = self._overlay_state()
        for canvas, st in self._ov.items():
            for state in [(a, b) for a in (False, True) for b in (False, True)]:
                if state in st["cache"]:
                    continue
                self._apply_overlay(info, state)
                st["toggle"] = True
                FigureCanvasAgg.draw(canvas)  # render into the buffer only, nothing shown
            self._apply_overlay(info, shown)
            buf = self._buffer(canvas)
            if any(v.shape != buf.shape for v in st["cache"].values()):
                st["cache"].clear()  # resized meanwhile: redraw at the new size
                canvas.draw_idle()
            elif shown in st["cache"]:
                buf[...] = st["cache"][shown]  # keep the buffer = what is on screen

    def _apply_overlay(self, info, state):
        plotting.set_overlay(info, "influence", state[0])
        plotting.set_overlay(info, "kill_step", state[1])
        self._overlay_state_drawn = state

    def _toggle_overlays(self):
        """Switches above the preview: show a cached bitmap if there is one, else redraw once."""
        info = getattr(self, "_preview_info", None)
        if info is None or PREVIEW_TAB not in self.figs:
            return
        state = self._overlay_state()
        self._apply_overlay(info, state)
        for canvas, st in self._ov.items():
            cached = st["cache"].get(state)
            buf = self._buffer(canvas) if cached is not None else None
            if buf is not None and buf.shape == cached.shape:
                buf[...] = cached
                canvas.blit()
            else:
                st["toggle"] = True
                canvas.draw_idle()
        self._preview_status(info)

    def _remember_view(self, _event=None):
        ax = getattr(self, "_preview_ax", None)
        if ax is not None:
            self._preview_view = (ax.elev, ax.azim)

    def on_save_results(self):
        """Export the last result: pick the folder and the formats, then write in the background."""
        res = self.result
        if res is None:
            return
        dlg = tk.Toplevel(self)
        dlg.title("Save results")
        dlg.transient(self)
        dlg.resizable(False, False)
        body = ttk.Frame(dlg, padding=14, style="Inner.TFrame")
        body.pack(fill="both", expand=True)
        folder = tk.StringVar(value=str(Path(self.fields["output_dir"].var.get() or "output").expanduser()))
        ttk.Label(body, text="Folder", style="Card.TLabel").grid(row=0, column=0, sticky="w")
        ttk.Entry(body, textvariable=folder, width=42).grid(row=0, column=1, sticky="we", padx=6)

        def browse():
            d = filedialog.askdirectory(parent=dlg, initialdir=folder.get() or ".")
            if d:
                folder.set(d)
        ttk.Button(body, text="Browse", style="Small.TButton", command=browse).grid(row=0, column=2)
        name = tk.StringVar(value=res.cfg.file_name)
        ttk.Label(body, text="File name", style="Card.TLabel").grid(row=1, column=0, sticky="w", pady=(8, 0))
        ttk.Entry(body, textvariable=name, width=42).grid(row=1, column=1, sticky="we", padx=6, pady=(8, 0))
        n_vox = int(res.matrix.size)
        h5_bytes = n_vox * (1 if res.cfg.h5_dtype == "uint8" else 8)
        h5_note = ("gzip, usually far smaller" if res.cfg.h5_compress else
                   "float64; uint8 in the Output tab is 8× smaller" if res.cfg.h5_dtype == "float64" else "uint8")
        opts = [(tk.BooleanVar(value=True), f"matrix as .h5   ≈ {_size(h5_bytes)}  ({h5_note})"),
                (tk.BooleanVar(value=False), f"matrix as .txt   ≈ {_size(2 * n_vox)}"),
                (tk.BooleanVar(value=True), "settings + results (.txt and reloadable .json)   ≈ 3 KB")]
        for i, (v, text) in enumerate(opts):
            ttk.Checkbutton(body, text=text, variable=v).grid(row=2 + i, column=1, columnspan=2, sticky="w",
                                                              pady=(6 if i == 0 else 0, 0))
        total = tk.StringVar()

        def update_total(*_):
            b = (h5_bytes if opts[0][0].get() else 0) + (2 * n_vox if opts[1][0].get() else 0) \
                + (3000 if opts[2][0].get() else 0)
            total.set(f"Total ≈ {_size(b)}" if b else "Nothing selected")
        for v, _ in opts:
            v.trace_add("write", update_total)
        update_total()
        ttk.Label(body, textvariable=total, style="CardMuted.TLabel").grid(row=5, column=1, sticky="w", pady=(6, 0))
        ttk.Checkbutton(body, text="Ask after every run", variable=self.ask_save).grid(
            row=6, column=0, columnspan=2, sticky="w", pady=(12, 0))
        btns = ttk.Frame(body, style="Inner.TFrame")
        btns.grid(row=6, column=1, columnspan=2, sticky="e", pady=(12, 0))

        def go():
            h5, txt, conf = (v.get() for v, _ in opts)
            if not (h5 or txt or conf):
                messagebox.showinfo("Nothing selected", "Tick at least one format.", parent=dlg)
                return
            import dataclasses
            out = dataclasses.replace(res, cfg=dataclasses.replace(res.cfg, file_name=name.get() or "root",
                                                                   output_dir=folder.get()))
            dlg.destroy()
            self.save_btn.configure(state="disabled")
            self.status.configure(text="Saving files…")
            threading.Thread(target=self._save_worker, args=(out, h5, txt, conf), daemon=True).start()
        ttk.Button(btns, text="Don't save", command=dlg.destroy).pack(side="right")
        ttk.Button(btns, text="Save", style="Accent.TButton", command=go).pack(side="right", padx=(0, 6))
        dlg.bind("<Return>", lambda e: go())
        dlg.bind("<Escape>", lambda e: dlg.destroy())
        dlg.grab_set()
        dlg.update_idletasks()  # centre on the main window
        x = self.winfo_rootx() + (self.winfo_width() - dlg.winfo_reqwidth()) // 2
        y = self.winfo_rooty() + (self.winfo_height() - dlg.winfo_reqheight()) // 3
        dlg.geometry(f"+{max(x, 0)}+{max(y, 0)}")
        self._save_dialog = dlg
        dlg.focus_force()  # so Enter / Esc work straight away

    def _save_worker(self, res, h5, txt, conf):
        from .pipeline import save_result

        try:
            files = save_result(res, log=lambda m: self.q.put(("log", m)), h5=h5, txt=txt, config=conf)
            self.q.put(("saved", files))
        except Exception as e:  # noqa: BLE001
            self.q.put(("savefail", e, traceback.format_exc()))

    def on_open_folder(self):
        path = Path(self.fields["output_dir"].var.get()).expanduser().resolve()
        path.mkdir(parents=True, exist_ok=True)
        if sys.platform.startswith("win"):
            os.startfile(path)  # noqa: S606
        elif sys.platform == "darwin":
            subprocess.Popen(["open", str(path)])
        else:
            subprocess.Popen(["xdg-open", str(path)])

    def on_run(self):
        if self.worker and self.worker.is_alive():
            return
        cfg = self._cfg_or_error()
        if not cfg:
            return
        self.run_btn.configure(state="disabled")
        self._run_cfg = cfg
        self.plots.select(self._plot_frames["Skeleton 3D"])
        self.progress.configure(value=0, maximum=100)
        self.status.configure(text="Growing…")
        self.log("—" * 40)
        self.worker = threading.Thread(target=self._work, args=(cfg,), daemon=True)
        self.worker.start()

    def _work(self, cfg):
        from .pipeline import run

        try:
            res = run(cfg,
                      progress=lambda it, n, nodes, left: self.q.put(("progress", it, n, nodes, left)),
                      log=lambda m: self.q.put(("log", m)),
                      stage=lambda name, frac, payload: self.q.put(("stage", name, frac, payload)))
            self.q.put(("done", res))
        except Exception as e:  # noqa: BLE001
            self.q.put(("error", e, traceback.format_exc()))

    # ------------------------------------------------------------- feedback
    def _poll(self):
        try:
            while True:
                msg = self.q.get_nowait()
                kind = msg[0]
                if kind == "loaded":
                    self._make_canvases()
                    self._set_busy(False, "Ready")
                    self._update_status_right(self.read_config_quiet())
                    self.log(msg[1])
                    self._live_preview()
                elif kind == "loadfail":
                    self.log(msg[2])
                    self.status.configure(text="Could not load libraries, see log")
                    text = str(msg[1])
                    if "Application Control" in text or "WinError 4551" in text:
                        text += ("\n\nWindows (Smart App Control or an App Control policy) is blocking a "
                                 "compiled Python library in this environment. This is not a bug in the "
                                 "generator. See 'Troubleshooting' in README.md: a fresh conda-forge "
                                 "environment usually fixes it.")
                    messagebox.showerror("Could not load libraries", text)
                elif kind == "progress":
                    _, it, n, nodes, left = msg
                    self.progress.configure(value=40 * it / n)
                    self.status.configure(text=f"Growing: iteration {it}/{n} · {nodes} nodes · {left} points left")
                elif kind == "stage":
                    self._on_stage(*msg[1:])
                elif kind == "log":
                    self.log(msg[1])
                elif kind == "done":
                    self._show_result(msg[1])
                elif kind == "saved":
                    self.save_btn.configure(state="normal")
                    self.status.configure(text=f"Saved {len(msg[1])} file(s)")
                elif kind == "savefail":
                    self.log(msg[2])
                    self.save_btn.configure(state="normal")
                    self.status.configure(text="Saving failed")
                    messagebox.showerror("Saving failed", str(msg[1]))
                elif kind == "error":
                    self.log(msg[2])
                    messagebox.showerror("Run failed", str(msg[1]))
                    self.run_btn.configure(state="normal")
                    self.status.configure(text="Failed")
        except queue.Empty:
            pass
        self.after(100, self._poll)

    STAGE_TEXT = {
        "voxelize": "Voxelizing branches…",
        "metrics": "Counting surface and isolated voxels…",
        "skeleton-analysis": "Analysing skeleton branches (skan)…",
        "save": "Saving files…",
    }

    def _on_stage(self, name, frac, payload):
        self.progress.configure(value=100 * frac)
        if name == "grown":
            skel, points = payload
            self.status.configure(text=f"Grown: {skel.n_nodes} nodes. Voxelizing…")
            self.tiles["nodes"].configure(text=f"{skel.n_nodes:,}")
            # show the skeleton right away, before voxelizing
            fig, canvas = self.figs["Skeleton 3D"]
            plotting.plot_skeleton(fig, skel, self._run_cfg, points)
            canvas.draw_idle()
            self._drawn = {"Skeleton 3D"}
        elif name in self.STAGE_TEXT:
            pct = f" {int(100 * (frac - 0.40) / 0.25)}%" if name == "voxelize" else ""
            self.status.configure(text=self.STAGE_TEXT[name] + pct)

    def _show_result(self, res):
        self.result = res
        self.run_btn.configure(state="normal")
        self.save_btn.configure(state="normal")
        # nothing is written automatically; ask (unless the run already saved per the Output settings)
        if self.ask_save.get() and not getattr(res, "files", None):
            self.after(300, self.on_save_results)
        self.progress.configure(value=self.progress["maximum"])
        s = res.stats
        self.status.configure(text=f"● Done in {res.timings['total']:.2f} s")
        keep = self._drawn & {"Skeleton 3D"}  # already drawn from the growth stage
        br = s["NO_OF_BRANCHES"]
        def num(x):
            return f"{x:,}".replace(",", "\u2009")  # thin-space digit grouping
        for key, val in [("vol", num(s["VOL_PIXELS"])), ("surf", num(s["SURF_VOL_PIXELS"])),
                         ("ratio", f"{s['SURF_TO_VOL_RATIO']:.4f}"), ("phi", f"{s['POROSITY']:.3e}"),
                         ("nodes", num(s["NO_OF_NODES"])),
                         ("branches", num(br) if isinstance(br, int) else "n/a")]:
            self.tiles[key].configure(text=val)
        self._update_status_right(res.cfg, res.timings["total"])
        self._drawn = keep
        self._lazy_plot()

    def _lazy_plot(self):
        """Draw the visible plot tab only (voxel plots of big domains take a moment)."""
        res = self.result
        if res is None:
            return
        name = self.plots.tab(self.plots.select(), "text")
        if name == PREVIEW_TAB or name in self._drawn:
            return
        fig, canvas = self.figs[name]
        cfg = res.cfg
        if name == "Skeleton 3D":
            plotting.plot_skeleton(fig, res.skeleton, cfg, res.points)
        elif name == "Projections":
            plotting.plot_projections(fig, res.matrix, cfg)
        elif name == "Voxels 3D":
            plotting.plot_voxels(fig, res.matrix, cfg, max_points=15_000)
        elif name == "Angles":
            plotting.plot_angles(fig, res.skeleton.phis, res.skeleton.thetas)
        elif name == "Branches":
            plotting.plot_branching(fig, res.branching)
        canvas.draw_idle()
        self._drawn.add(name)

    def log(self, text):
        self.log_text.configure(state="normal")
        self.log_text.insert("end", text + "\n")
        self.log_text.see("end")
        self.log_text.configure(state="disabled")


def _windows_dpi_awareness():
    """Ask Windows for sharp text on scaled displays instead of a blurry bitmap stretch.
    Tk then scales its fonts by itself; the window size above follows the scaling too."""
    if not sys.platform.startswith("win"):
        return
    try:
        import ctypes
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)  # system DPI aware
        except Exception:  # noqa: BLE001 - older Windows
            ctypes.windll.user32.SetProcessDPIAware()
    except Exception:  # noqa: BLE001
        pass


def main(argv=None):
    import argparse

    p = argparse.ArgumentParser(prog="rootgen gui")
    p.add_argument("-c", "--config", help="JSON or legacy config.py to load at start")
    args = p.parse_args(argv)
    cfg = None
    if args.config:
        cfg = RootConfig.from_legacy_py(args.config) if args.config.endswith(".py") else RootConfig.load_json(args.config)
    _windows_dpi_awareness()
    App(cfg).mainloop()


if __name__ == "__main__":
    main()
