#!/usr/bin/env python3
"""
Graphical Mask (Tkinter GUI) for generating Fastwind v10/11 INDAT.DAT files.
Follows Fastwind User Manual (J. Puls, 2026), Chapter I/IV.1.
"""

import os
import platform
import re
import subprocess
import tkinter as tk
from tkinter import filedialog, messagebox

from indat_helpers import (
    PARAM_LIMITS,
    format_indat_lines,
    parse_float,
    parse_indat_file,
    validate_indat_values,
)

# Color scheme (Choice A: Crisp Slate & White Cards):
#   RED   -> Required parameter (must be filled by user)
#   BLACK -> Pre-filled default value (can be kept or modified)
#   BLUE  -> Optional / conditional parameter
COLOR_REQ = "#C62828"           # Red
COLOR_DEF = "#111111"           # Black
COLOR_OPT = "#1565C0"           # Blue
COLOR_HDR = "#0F172A"           # Deep slate navy for section headers
COLOR_SUB = "#334155"           # Muted slate for subtitles/notes
COLOR_BG = "#F1F5F9"            # Cool slate canvas background
COLOR_HDR_BG = "#E2E8F0"        # Header & bottom bar background
COLOR_CARD_BG = "#FFFFFF"       # Standard card surface
COLOR_CARD_BORDER = "#CBD5E1"   # Subtle slate card border
COLOR_COND_BG = "#EFF6FF"       # Soft blue tint for conditional blocks
COLOR_COND_BORDER = "#93C5FD"   # Soft blue border for conditional blocks
COLOR_ENTRY_BORDER = "#94A3B8"  # Crisp entry border
COLOR_ENTRY_FOCUS = "#1565C0"   # Focus ring color
COLOR_ERR_BG = "#FFE6E6"        # Soft pink highlight for invalid inputs
COLOR_WARN = "#B45309"          # Warm amber for non-blocking warnings
COLOR_WARN_BG = "#FEF3C7"       # Soft amber highlight for warning inputs


def enable_windows_dpi_awareness():
    """Enable per-monitor DPI awareness on Windows before creating Tk root."""
    if platform.system() != "Windows":
        return
    try:
        import ctypes
        ctypes.windll.shcore.SetProcessDpiAwareness(2)
    except Exception:
        try:
            import ctypes
            ctypes.windll.user32.SetProcessDPIAware()
        except Exception:
            pass


def get_active_monitor_geometry(root):
    """Return (mon_x, mon_y, mon_w, mon_h, dpi_scale) for the active monitor."""
    sys_name = platform.system()

    if sys_name == "Windows":
        try:
            import ctypes
            from ctypes import wintypes

            class RECT(ctypes.Structure):
                _fields_ = [
                    ("left", wintypes.LONG),
                    ("top", wintypes.LONG),
                    ("right", wintypes.LONG),
                    ("bottom", wintypes.LONG),
                ]

            class MONITORINFO(ctypes.Structure):
                _fields_ = [
                    ("cbSize", wintypes.DWORD),
                    ("rcMonitor", RECT),
                    ("rcWork", RECT),
                    ("dwFlags", wintypes.DWORD),
                ]

            pt = wintypes.POINT()
            ctypes.windll.user32.GetCursorPos(ctypes.byref(pt))
            hmon = ctypes.windll.user32.MonitorFromPoint(pt, 2)
            mi = MONITORINFO()
            mi.cbSize = ctypes.sizeof(MONITORINFO)
            ctypes.windll.user32.GetMonitorInfoW(hmon, ctypes.byref(mi))

            mon_x = mi.rcWork.left
            mon_y = mi.rcWork.top
            mon_w = mi.rcWork.right - mi.rcWork.left
            mon_h = mi.rcWork.bottom - mi.rcWork.top

            dpi_x = ctypes.c_uint()
            dpi_y = ctypes.c_uint()
            try:
                ctypes.windll.shcore.GetDpiForMonitor(
                    hmon, 0, ctypes.byref(dpi_x), ctypes.byref(dpi_y)
                )
                dpi_scale = dpi_x.value / 96.0
            except Exception:
                dpi_scale = max(1.0, mon_h / 1080.0)

            return mon_x, mon_y, mon_w, mon_h, dpi_scale
        except Exception:
            pass

    if sys_name == "Linux":
        try:
            out = subprocess.check_output(["xrandr", "--current"], text=True, stderr=subprocess.DEVNULL)
            monitors = []
            for line in out.splitlines():
                m = re.search(r"\bconnected\b(?:\s+primary)?\s+(\d+)x(\d+)\+(\d+)\+(\d+)", line)
                if m:
                    w, h, x, y = map(int, m.groups())
                    is_primary = "primary" in line
                    monitors.append((is_primary, x, y, w, h))
            if monitors:
                monitors.sort(key=lambda item: (not item[0], item[1]))
                _, mon_x, mon_y, mon_w, mon_h = monitors[0]
                dpi_scale = max(1.0, mon_h / 1080.0)
                return mon_x, mon_y, mon_w, mon_h, dpi_scale
        except Exception:
            pass

    mon_w = root.winfo_screenwidth()
    mon_h = root.winfo_screenheight()
    dpi_scale = max(1.0, mon_h / 1080.0)
    return 0, 0, mon_w, mon_h, dpi_scale


class IndatGeneratorGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("Fastwind v10/11 — INDAT.DAT Graphical Input Mask")
        self.root.configure(bg=COLOR_BG)

        mon_x, mon_y, mon_w, mon_h, dpi_scale = get_active_monitor_geometry(self.root)
        res_scale = mon_h / 1080.0
        self.scale = max(1.0, min(2.4, max(dpi_scale, res_scale)))

        win_w = min(int(1280 * self.scale), int(mon_w * 0.90))
        win_h = min(int(920 * self.scale), int(mon_h * 0.90))
        pos_x = mon_x + max(0, (mon_w - win_w) // 2)
        pos_y = mon_y + max(0, (mon_h - win_h) // 2)
        self.root.geometry(f"{win_w}x{win_h}+{pos_x}+{pos_y}")

        self.fields = {}
        self.field_roles = {}
        self.field_labels = {}
        self.xihe_user_modified = False
        self._mousewheel_active = False
        self.last_indat_dir = None

        self.row11_thick_frame = None
        self.row12_frame = None
        self.row12_a2_frame = None
        self.row12_anchor = None
        self.extra_abund_frame = None
        self.xray_inputs_frame = None

        self.show_extra_abund_var = tk.BooleanVar(value=False)
        self.include_xrays_var = tk.BooleanVar(value=False)

        self._setup_fonts()
        self._build_layout()
        self._apply_defaults()
        self._bind_dynamic_events()
        self._bind_zoom_shortcuts()

    def _setup_fonts(self):
        s = self.scale
        sys_name = platform.system()
        if sys_name == "Windows":
            ui_font = "Segoe UI"
            mono_font = "Consolas"
        elif sys_name == "Darwin":
            ui_font = "SF Pro Text"
            mono_font = "Menlo"
        else:
            ui_font = "DejaVu Sans"
            mono_font = "DejaVu Sans Mono"

        self.font_title = (ui_font, max(11, int(round(13 * s))), "bold")
        self.font_sub = (ui_font, max(8, int(round(9 * s))))
        self.font_legend = (ui_font, max(9, int(round(9.5 * s))), "bold")
        self.font_sec = (ui_font, max(9, int(round(10 * s))), "bold")
        self.font_lbl = (ui_font, max(8, int(round(9 * s))))
        self.font_note = (ui_font, max(8, int(round(8.5 * s))), "italic")
        self.font_entry = (mono_font, max(9, int(round(10 * s))))
        self.font_status = (ui_font, max(8, int(round(9 * s))))
        self.font_btn = (ui_font, max(8, int(round(8.8 * s))), "bold")

    def _rescale_all(self, new_scale):
        self.scale = max(0.8, min(2.8, new_scale))
        self._setup_fonts()
        self._update_widget_fonts(self.root)

    def _update_widget_fonts(self, widget):
        role = getattr(widget, "_font_role", None)
        if role and hasattr(self, role):
            try:
                widget.configure(font=getattr(self, role))
            except Exception:
                pass
        for child in widget.winfo_children():
            self._update_widget_fonts(child)

    def _bind_zoom_shortcuts(self):
        self.root.bind("<Control-plus>", lambda e: self._rescale_all(self.scale + 0.15))
        self.root.bind("<Control-equal>", lambda e: self._rescale_all(self.scale + 0.15))
        self.root.bind("<Control-minus>", lambda e: self._rescale_all(self.scale - 0.15))
        self.root.bind("<Control-0>", lambda e: self._rescale_all(1.0))

    def _tag_font(self, widget, role):
        widget._font_role = role
        return widget

    def _build_layout(self):
        pad_x = max(10, int(round(14 * self.scale)))
        pad_y = max(5, int(round(7 * self.scale)))

        # --- Top Header & Color Legend ---
        header = tk.Frame(self.root, bg=COLOR_HDR_BG, pady=pad_y, padx=pad_x)
        header.pack(fill="x")

        lbl_t = tk.Label(
            header,
            text="Fastwind v10/11 — INDAT.DAT Graphical Input Mask",
            font=self.font_title,
            bg=COLOR_HDR_BG,
            fg=COLOR_HDR,
        )
        self._tag_font(lbl_t, "font_title").pack(anchor="w")

        lbl_s = tk.Label(
            header,
            text="Fastwind Manual, Chapter I/IV.1  |  Multi-value inputs accept commas or spaces  |  Conditional sections adapt automatically  |  Zoom: Ctrl + / Ctrl - / Ctrl 0",
            font=self.font_sub,
            bg=COLOR_HDR_BG,
            fg=COLOR_SUB,
        )
        self._tag_font(lbl_s, "font_sub").pack(anchor="w")

        legend_frame = tk.Frame(
            header,
            bg=COLOR_CARD_BG,
            highlightbackground=COLOR_CARD_BORDER,
            highlightthickness=1,
            bd=0,
            padx=10,
            pady=5,
        )
        legend_frame.pack(fill="x", pady=(pad_y, 0))

        l0 = tk.Label(legend_frame, text="Color Scheme:   ", font=self.font_legend, bg=COLOR_CARD_BG, fg=COLOR_HDR)
        self._tag_font(l0, "font_legend").pack(side="left")

        l1 = tk.Label(legend_frame, text="■ RED = Required input     ", font=self.font_legend, bg=COLOR_CARD_BG, fg=COLOR_REQ)
        self._tag_font(l1, "font_legend").pack(side="left")

        l2 = tk.Label(legend_frame, text="■ BLACK = Pre-filled default value     ", font=self.font_legend, bg=COLOR_CARD_BG, fg=COLOR_DEF)
        self._tag_font(l2, "font_legend").pack(side="left")

        l3 = tk.Label(legend_frame, text="■ BLUE = Optional / conditional value     ", font=self.font_legend, bg=COLOR_CARD_BG, fg=COLOR_OPT)
        self._tag_font(l3, "font_legend").pack(side="left")

        l4 = tk.Label(legend_frame, text="■ AMBER = Non-blocking warning", font=self.font_legend, bg=COLOR_CARD_BG, fg=COLOR_WARN)
        self._tag_font(l4, "font_legend").pack(side="left")

        hdr_sep = tk.Frame(self.root, bg=COLOR_CARD_BORDER, height=1)
        hdr_sep.pack(fill="x")

        # --- Bottom Status Textbox & Action Buttons ---
        bottom_container = tk.Frame(self.root, bg=COLOR_HDR_BG, padx=pad_x, pady=pad_y)
        bottom_container.pack(side="bottom", fill="x")

        btm_sep = tk.Frame(self.root, bg=COLOR_CARD_BORDER, height=1)
        btm_sep.pack(side="bottom", fill="x")

        status_lbl = tk.Label(
            bottom_container,
            text="Validation & Status Messages:",
            font=self.font_sec,
            bg=COLOR_HDR_BG,
            fg=COLOR_HDR,
        )
        self._tag_font(status_lbl, "font_sec").pack(anchor="w")

        status_box_frame = tk.Frame(
            bottom_container,
            highlightbackground=COLOR_CARD_BORDER,
            highlightthickness=1,
            bd=0,
            bg=COLOR_CARD_BG,
        )
        status_box_frame.pack(fill="x", pady=(3, pad_y))

        self.status_text = tk.Text(
            status_box_frame,
            height=4,
            wrap="word",
            font=self.font_status,
            bg=COLOR_CARD_BG,
            fg="#1E293B",
            relief="flat",
            bd=0,
            state="disabled",
            padx=8,
            pady=5,
        )
        self._tag_font(self.status_text, "font_status")
        status_scroll = tk.Scrollbar(status_box_frame, orient="vertical", command=self.status_text.yview)
        self.status_text.configure(yscrollcommand=status_scroll.set)
        self.status_text.pack(side="left", fill="x", expand=True)
        status_scroll.pack(side="right", fill="y")

        self.status_text.tag_configure("err", foreground=COLOR_REQ)
        self.status_text.tag_configure("warn", foreground=COLOR_WARN)
        self.status_text.tag_configure("ok", foreground="#1B5E20")
        self.status_text.tag_configure("info", foreground="#334155")

        btn_bar = tk.Frame(bottom_container, bg=COLOR_HDR_BG)
        btn_bar.pack(fill="x")

        b_save = tk.Button(
            btn_bar,
            text="Save INDAT.DAT...",
            command=self.save_indat,
            bg="#15803D",
            activebackground="#166534",
            fg="white",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=self.font_btn,
            padx=11,
            pady=4,
        )
        self._tag_font(b_save, "font_btn").pack(side="right", padx=(4, 0))

        b_prev = tk.Button(
            btn_bar,
            text="Preview INDAT.DAT",
            command=self.preview_indat,
            bg="#1D4ED8",
            activebackground="#1E40AF",
            fg="white",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=self.font_btn,
            padx=10,
            pady=4,
        )
        self._tag_font(b_prev, "font_btn").pack(side="right", padx=4)

        b_mkdir = tk.Button(
            btn_bar,
            text="Create Model Directory",
            command=self.create_model_directory,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=9,
            pady=3,
        )
        self._tag_font(b_mkdir, "font_lbl").pack(side="right", padx=4)

        b_def = tk.Button(
            btn_bar,
            text="Reset Defaults",
            command=self._apply_defaults,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=9,
            pady=3,
        )
        self._tag_font(b_def, "font_lbl").pack(side="right", padx=4)

        b_clr = tk.Button(
            btn_bar,
            text="Clear All",
            command=self.clear_all,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=9,
            pady=3,
        )
        self._tag_font(b_clr, "font_lbl").pack(side="right", padx=4)

        # --- Scrollable Canvas Area ---
        container = tk.Frame(self.root, bg=COLOR_BG)
        container.pack(fill="both", expand=True)

        self.canvas = tk.Canvas(container, bg=COLOR_BG, highlightthickness=0, bd=0)
        scrollbar = tk.Scrollbar(container, orient="vertical", command=self.canvas.yview)
        self.scroll_frame = tk.Frame(self.canvas, bg=COLOR_BG, padx=pad_x, pady=pad_y)

        self.scroll_frame.bind(
            "<Configure>",
            lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")),
        )
        self.canvas_window = self.canvas.create_window((0, 0), window=self.scroll_frame, anchor="nw")
        self.canvas.bind(
            "<Configure>",
            lambda e: self.canvas.itemconfig(self.canvas_window, width=e.width),
        )
        self.canvas.configure(yscrollcommand=scrollbar.set)

        self.canvas.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")

        # Scoped mousewheel scrolling (active only while pointer is over the main scroll area)
        container.bind("<Enter>", self._enable_mousewheel)
        container.bind("<Leave>", self._disable_mousewheel)

        # --- Start Options Bar above Line 1 ---
        start_box = self._add_row_box("Start Options — Load Existing INDAT.DAT or Start Fresh")
        lbl_load = tk.Label(
            start_box,
            text="Would you like to read in an existing INDAT.DAT file to pre-fill all fields?",
            font=self.font_lbl,
            bg=COLOR_CARD_BG,
            fg="#1E293B",
        )
        self._tag_font(lbl_load, "font_lbl").pack(side="left", padx=(2, 12))

        b_load = tk.Button(
            start_box,
            text="Load Existing INDAT.DAT...",
            command=self.load_existing_indat,
            bg="#1D4ED8",
            activebackground="#1E40AF",
            fg="white",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=self.font_btn,
            padx=10,
            pady=3,
        )
        self._tag_font(b_load, "font_btn").pack(side="left", padx=4)

        # ======================================================================
        # ROWS FOLLOWING INDAT.DAT EXACTLY
        # ======================================================================

        # Line 1
        r1 = self._add_row_box("Line 1 — Model Directory")
        self._add_field(r1, "modname", "Model name (max 30 chars):", width=32, role="req")

        # Line 2
        r2 = self._add_row_box("Line 2 — NLTE Electron Density, He I & Iteration Control")
        self._add_field(r2, "optneupdate", "optneupdate (T/F):", width=6, role="def")
        self._add_field(r2, "helone", "helone (T/F):", width=6, role="def")
        self._add_field(r2, "itlast", "itlast (n1):", width=8, role="def")
        self._add_field(r2, "itmore", "itmore (n2):", width=8, role="req")

        # Line 3
        r3 = self._add_row_box("Line 3 — CMF Line Selection (optmixed)")
        self._add_field(r3, "optmixed", "optmixed (currently only 0. allowed):", width=10, role="def")

        # Line 4
        r4 = self._add_row_box("Line 4 — Stellar Parameters (at tau_Lucy = 2/3)")
        self._add_field(r4, "teff", "Teff [K]:", width=16, role="req")
        self._add_field(r4, "logg", "log g [cgs]:", width=16, role="req")
        self._add_field(r4, "rstar", "R / Rsun:", width=16, role="req")

        # Line 5
        r5 = self._add_row_box("Line 5 — Outer Boundary & Minimum Temperature Ratio")
        self._add_field(r5, "rmax", "Rmax / Rstar:", width=16, role="req")
        self._add_field(r5, "tmin", "Tmin / Teff:", width=16, role="def")

        # Line 6
        r6 = self._add_row_box("Line 6 — Wind Parameters")
        self._add_field(r6, "mdot", "Mdot [Msun/yr]:", width=14, role="req")
        self._add_field(r6, "vmin", "vmin [km/s]:", width=10, role="def")
        self._add_field(r6, "vinf", "vinf [km/s]:", width=10, role="req")
        self._add_field(r6, "beta", "beta:", width=8, role="req")
        self._add_field(r6, "vdiv", "vdiv [v_sound]:", width=8, role="def")

        # Line 7
        r7 = self._add_row_box("Line 7 — Helium Abundance & Initial Ionization (XIHE auto-updates from Teff unless edited)")
        self._add_field(r7, "yhein", "N(He)/N(H):", width=16, role="req")
        self._add_field(r7, "xihe", "XIHE (0=A-stars, 1=B-stars, 2=O-stars):", width=16, role="req")

        # Line 8
        r8 = self._add_row_box("Line 8 — Structure & Radiative Transfer Switches")
        r8_inputs = tk.Frame(r8, bg=COLOR_CARD_BG)
        r8_inputs.pack(fill="x")
        self._add_field(r8_inputs, "optmod", "optmod (T/F):", width=6, role="def")
        self._add_field(r8_inputs, "optlucy", "optlucy (T/F):", width=6, role="def")
        self._add_field(r8_inputs, "megas", "megas (T/F):", width=6, role="def")
        self._add_field(r8_inputs, "accel", "accel (T/F):", width=6, role="def")
        self._add_field(r8_inputs, "optcmf1", "optcmf1 (T/F):", width=6, role="def")
        lbl_l8_note = tk.Label(
            r8,
            text="Note: Change optlucy to F if NLTE Hopf parameters (Line 12) are to be used.",
            font=self.font_note,
            bg=COLOR_CARD_BG,
            fg=COLOR_SUB,
        )
        self._tag_font(lbl_l8_note, "font_note").pack(anchor="w", pady=(3, 0))

        # Line 9
        r9 = self._add_row_box("Line 9 — Microturbulence & Background Metallicity")
        self._add_field(r9, "vturb", "vturb [km/s]:", width=16, role="req")
        self._add_field(r9, "metallicity", "metallicity [Z_sun]:", width=16, role="req")
        self._add_field(r9, "lines", "lines (T/F):", width=6, role="def")
        self._add_field(r9, "lines_in_model", "lines_in_model (T/F):", width=6, role="def")

        # Line 10
        r10 = self._add_row_box("Line 10 — Temperature Correction Scheme")
        self._add_field(r10, "enatcor", "enatcor (T/F):", width=6, role="def")
        self._add_field(r10, "expansion", "expansion (currently only F allowed):", width=6, role="def")
        self._add_field(r10, "set_first", "set_first:", width=8, role="def")
        self._add_field(r10, "set_step", "set_step:", width=8, role="def")

        # Line 11
        r11 = self._add_row_box("Line 11 — Wind Clumping (Lines 11_a1 to 11_a5)")
        r11_row1 = tk.Frame(r11, bg=COLOR_CARD_BG)
        r11_row1.pack(fill="x")
        self._add_field(r11_row1, "optthick", "Line 11_a1 optthick (T or empty):", width=10, role="opt")
        self._add_field(
            r11_row1,
            "clump_params",
            "Line 11_a2 clumping params (up to 10). Unclumped: 1, 0.1, 0.2. Example for thin cl.: 10., 0.05, 0.1",
            width=38,
            role="req",
        )

        self.row11_thick_frame = tk.Frame(
            r11,
            bg=COLOR_COND_BG,
            highlightbackground=COLOR_COND_BORDER,
            highlightthickness=1,
            padx=8,
            pady=6,
        )
        self._add_field(self.row11_thick_frame, "fic_field", "Line 11_a3 fic (up to 10):", width=38, role="opt", card_bg=COLOR_COND_BG)
        self._add_field(self.row11_thick_frame, "fvel_field", "Line 11_a4 fvel (up to 10):", width=38, role="opt", card_bg=COLOR_COND_BG)
        self._add_field(self.row11_thick_frame, "hpor_field", "Line 11_a5 hpor (up to 10):", width=38, role="opt", card_bg=COLOR_COND_BG)

        # Line 12 (Dynamic: shown ONLY when optlucy = F)
        self.row12_frame = self._add_row_box(
            "Line 12 — NLTE Hopf Function Parameters (active since optlucy = F)",
            pack_now=False,
            conditional=True,
        )
        r12_inner = tk.Frame(self.row12_frame, bg=COLOR_COND_BG)
        r12_inner.pack(fill="x")
        self._add_field(r12_inner, "hopfself", "Line 12_a1 hopfself (T/F):", width=8, role="req", card_bg=COLOR_COND_BG)

        self.row12_a2_frame = tk.Frame(r12_inner, bg=COLOR_COND_BG)
        self._add_field(self.row12_a2_frame, "qinf", "Line 12_a2 qinf:", width=10, role="req", card_bg=COLOR_COND_BG)
        self._add_field(self.row12_a2_frame, "q0", "q0:", width=10, role="req", card_bg=COLOR_COND_BG)
        self._add_field(self.row12_a2_frame, "gamma", "gamma:", width=10, role="req", card_bg=COLOR_COND_BG)

        # Line 13_a
        r13a = self._add_row_box("Line 13_a — Custom Element Abundances (Optional, up to 28 elements)")
        self.row12_anchor = r13a

        lbl_13a_1 = tk.Label(
            r13a,
            text="Optional Custom Element Abundances, in arbitrary order, without H and He. Element names ONLY CAPITAL, e.g., C, N, O, SI, MG.",
            font=self.font_note,
            bg=COLOR_CARD_BG,
            fg=COLOR_OPT,
        )
        self._tag_font(lbl_13a_1, "font_note").pack(anchor="w")

        lbl_13a_2 = tk.Label(
            r13a,
            text="If number > 0: log10(abund/H) relative to H = 12 (e.g., 8.0)   |   If number < 0: log10(abund/H) directly (e.g., -4.0)",
            font=self.font_note,
            bg=COLOR_CARD_BG,
            fg=COLOR_OPT,
        )
        self._tag_font(lbl_13a_2, "font_note").pack(anchor="w", pady=(0, 4))

        for row_idx in range(2):
            sub = tk.Frame(r13a, bg=COLOR_CARD_BG)
            sub.pack(fill="x", pady=2)
            for col_idx in range(4):
                slot = row_idx * 4 + col_idx + 1
                self._add_field(sub, f"el_{slot}", f"El {slot}:", width=5, role="opt")
                self._add_field(sub, f"ab_{slot}", "Abund:", width=8, role="opt")

        chk_more_el = tk.Checkbutton(
            r13a,
            text="More than 8 elements required (show slots 9–28)",
            variable=self.show_extra_abund_var,
            command=self._toggle_extra_abundances,
            font=self.font_lbl,
            bg=COLOR_CARD_BG,
            activebackground=COLOR_CARD_BG,
            selectcolor=COLOR_CARD_BG,
            fg=COLOR_OPT,
            activeforeground=COLOR_OPT,
        )
        self._tag_font(chk_more_el, "font_lbl").pack(anchor="w", pady=(4, 2))

        self.extra_abund_frame = tk.Frame(
            r13a,
            bg=COLOR_COND_BG,
            highlightbackground=COLOR_COND_BORDER,
            highlightthickness=1,
            padx=8,
            pady=6,
        )
        sub = None
        for slot in range(9, 29):
            if (slot - 9) % 4 == 0:
                sub = tk.Frame(self.extra_abund_frame, bg=COLOR_COND_BG)
                sub.pack(fill="x", pady=2)
            self._add_field(sub, f"el_{slot}", f"El {slot}:", width=5, role="opt", card_bg=COLOR_COND_BG)
            self._add_field(sub, f"ab_{slot}", "Abund:", width=8, role="opt", card_bg=COLOR_COND_BG)

        # Line 13_b (XRAYS with checkbox)
        r13b = self._add_row_box("Line 13_b — Wind-Embedded X-Rays (Optional)")
        lbl_13b_note = tk.Label(
            r13b,
            text="Allows different descriptions of radiative shocks, discriminated by the value of px (see Fastwind Manual). Standard range Teff > 25,000 K and Z ne 0.",
            font=self.font_note,
            bg=COLOR_CARD_BG,
            fg=COLOR_OPT,
        )
        self._tag_font(lbl_13b_note, "font_note").pack(anchor="w", pady=(0, 3))

        chk_xray = tk.Checkbutton(
            r13b,
            text="Include XRAYS",
            variable=self.include_xrays_var,
            command=self._toggle_xray_inputs,
            font=self.font_lbl,
            bg=COLOR_CARD_BG,
            activebackground=COLOR_CARD_BG,
            selectcolor=COLOR_CARD_BG,
            fg=COLOR_OPT,
            activeforeground=COLOR_OPT,
        )
        self._tag_font(chk_xray, "font_lbl").pack(anchor="w")

        self.xray_inputs_frame = tk.Frame(
            r13b,
            bg=COLOR_COND_BG,
            highlightbackground=COLOR_COND_BORDER,
            highlightthickness=1,
            padx=8,
            pady=6,
        )
        self._add_field(self.xray_inputs_frame, "xray_fx", "Line 13_b1 f_X (or n_s0):", width=16, role="opt", card_bg=COLOR_COND_BG)
        self._add_field(
            self.xray_inputs_frame,
            "xray_params",
            "Line 13_b2 gamx, mx, rminx, uinfx, px:",
            width=38,
            role="opt",
            card_bg=COLOR_COND_BG,
        )

        self._set_status("Ready. Load an existing INDAT.DAT or fill in required (RED) fields and click 'Save INDAT.DAT...'.", "info")

    def _add_row_box(self, title, pack_now=True, conditional=False):
        pad_y = max(4, int(round(5 * self.scale)))
        card_bg = COLOR_COND_BG if conditional else COLOR_CARD_BG
        border_col = COLOR_COND_BORDER if conditional else COLOR_CARD_BORDER

        card = tk.Frame(
            self.scroll_frame,
            bg=card_bg,
            highlightbackground=border_col,
            highlightthickness=1,
            bd=0,
            padx=12,
            pady=max(6, int(round(8 * self.scale))),
        )
        card._pack_pady = pad_y

        lbl_title = tk.Label(
            card,
            text=title,
            font=self.font_sec,
            bg=card_bg,
            fg=COLOR_HDR,
        )
        self._tag_font(lbl_title, "font_sec").pack(anchor="w", pady=(0, max(4, int(round(5 * self.scale)))))

        body = tk.Frame(card, bg=card_bg)
        body.pack(fill="x")
        body._outer_card = card

        if pack_now:
            card.pack(fill="x", pady=pad_y)
        return body

    def _add_field(self, parent, key, label_text, width=12, role="req", card_bg=COLOR_CARD_BG):
        color = {"req": COLOR_REQ, "def": COLOR_DEF, "opt": COLOR_OPT}[role]
        lbl = tk.Label(parent, text=label_text, font=self.font_lbl, bg=card_bg, fg=color)
        self._tag_font(lbl, "font_lbl").pack(side="left", padx=(2, 4))

        ent = tk.Entry(
            parent,
            width=width,
            font=self.font_entry,
            fg=color,
            bg="#FFFFFF",
            insertbackground=color,
            relief="flat",
            bd=2,
            highlightthickness=1,
            highlightbackground=COLOR_ENTRY_BORDER,
            highlightcolor=COLOR_ENTRY_FOCUS,
        )
        self._tag_font(ent, "font_entry").pack(side="left", padx=(0, 12))

        self.fields[key] = ent
        self.field_roles[key] = role
        self.field_labels[key] = lbl
        return ent

    def _set_field_role_and_value(self, key, role, value=None):
        if key not in self.fields:
            return
        color = {"req": COLOR_REQ, "def": COLOR_DEF, "opt": COLOR_OPT}[role]
        self.field_roles[key] = role
        self.field_labels[key].configure(fg=color)
        ent = self.fields[key]
        ent.configure(fg=color, insertbackground=color)
        if value is not None:
            ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)
            ent.delete(0, tk.END)
            ent.insert(0, value)

    def _clear_error_highlights(self):
        for ent in self.fields.values():
            ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)

    def _mark_error_field(self, key):
        if key in self.fields:
            self.fields[key].configure(bg=COLOR_ERR_BG, highlightbackground=COLOR_REQ)

    def _mark_warning_field(self, key):
        if key in self.fields:
            self.fields[key].configure(bg=COLOR_WARN_BG, highlightbackground=COLOR_WARN)

    def _set_status(self, message, tag="info"):
        self.status_text.configure(state="normal")
        self.status_text.delete("1.0", tk.END)
        self.status_text.insert(tk.END, message, tag)
        self.status_text.configure(state="disabled")

    def _set_status_segments(self, segments):
        """Insert a sequence of (text, tag) pairs into the status box."""
        self.status_text.configure(state="normal")
        self.status_text.delete("1.0", tk.END)
        for text, tag in segments:
            self.status_text.insert(tk.END, text, tag)
        self.status_text.configure(state="disabled")

    def _bind_dynamic_events(self):
        def bind_live_change(widget, callback):
            widget.bind("<KeyRelease>", callback)
            widget.bind("<FocusOut>", callback)
            widget.bind("<<Paste>>", lambda e: self.root.after(10, callback))
            widget.bind("<<Cut>>", lambda e: self.root.after(10, callback))

        bind_live_change(self.fields["teff"], self._on_teff_changed)
        self.fields["xihe"].bind("<KeyRelease>", self._on_xihe_key)
        self.fields["xihe"].bind("<FocusOut>", self._on_xihe_focus_out)
        self.fields["xihe"].bind("<<Paste>>", lambda e: self.root.after(10, self._on_xihe_key))
        self.fields["xihe"].bind("<<Cut>>", lambda e: self.root.after(10, self._on_xihe_key))
        bind_live_change(self.fields["optlucy"], self._update_dynamic_visibility)
        bind_live_change(self.fields["hopfself"], self._update_dynamic_visibility)
        bind_live_change(self.fields["optthick"], self._update_dynamic_visibility)

    def _toggle_extra_abundances(self):
        if self.show_extra_abund_var.get():
            self.extra_abund_frame.pack(fill="x", pady=(4, 0))
        else:
            self.extra_abund_frame.pack_forget()

    def _toggle_xray_inputs(self):
        if self.include_xrays_var.get():
            self.xray_inputs_frame.pack(fill="x", pady=(5, 0))
        else:
            self.xray_inputs_frame.pack_forget()

    def _update_dynamic_visibility(self, event=None):
        optthick_val = self._get("optthick").upper()
        if optthick_val in ("T", "TRUE", "THICK", "THICK T"):
            if not self.row11_thick_frame.winfo_ismapped():
                self.row11_thick_frame.pack(fill="x", pady=(6, 0))
        else:
            if self.row11_thick_frame.winfo_ismapped():
                self.row11_thick_frame.pack_forget()

        row12_card = getattr(self.row12_frame, "_outer_card", self.row12_frame)
        anchor_card = getattr(self.row12_anchor, "_outer_card", self.row12_anchor)

        optlucy_val = self._get("optlucy").upper()
        if optlucy_val in ("F", "FALSE"):
            if not row12_card.winfo_ismapped():
                pack_kwargs = {"fill": "x", "pady": getattr(row12_card, "_pack_pady", 5)}
                if anchor_card is not None:
                    pack_kwargs["before"] = anchor_card
                row12_card.pack(**pack_kwargs)
            hopfself_val = self._get("hopfself").upper()
            if hopfself_val in ("F", "FALSE"):
                if not self.row12_a2_frame.winfo_ismapped():
                    self.row12_a2_frame.pack(side="left", padx=(6, 0))
            else:
                if self.row12_a2_frame.winfo_ismapped():
                    self.row12_a2_frame.pack_forget()
        else:
            if row12_card.winfo_ismapped():
                row12_card.pack_forget()

    def _check_xihe_consistency_live(self):
        """Highlight xihe in amber and show a non-blocking warning if inconsistent with Teff."""
        raw_xihe = self.fields["xihe"].get().strip()
        raw_teff = self.fields["teff"].get().strip()
        ent = self.fields["xihe"]
        if not raw_xihe:
            ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)
            return
        try:
            xihe_val = parse_float(raw_xihe)
            teff_val = parse_float(raw_teff) if raw_teff else None
        except ValueError:
            ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)
            return

        if xihe_val not in (0.0, 1.0, 2.0):
            ent.configure(bg=COLOR_ERR_BG, highlightbackground=COLOR_REQ)
            return

        teff_min, teff_max, teff_smin, teff_smax = PARAM_LIMITS["teff"]
        teff_in_bounds = teff_val is not None
        if teff_in_bounds and teff_min is not None:
            teff_in_bounds = teff_val > teff_min if teff_smin else teff_val >= teff_min
        if teff_in_bounds and teff_max is not None:
            teff_in_bounds = teff_val < teff_max if teff_smax else teff_val <= teff_max

        warn_msg = None
        if teff_in_bounds:
            if teff_val < 12000.0 and xihe_val != 0.0:
                warn_msg = (
                    f"Warning (Line 7): XIHE = {raw_xihe} might be inconsistent with "
                    f"Teff = {raw_teff} K (expected 0 for A-stars, Teff < 12,000 K)."
                )
            elif 12000.0 <= teff_val < 25000.0 and xihe_val != 1.0:
                warn_msg = (
                    f"Warning (Line 7): XIHE = {raw_xihe} might be inconsistent with "
                    f"Teff = {raw_teff} K (expected 1 for B-stars, 12,000 <= Teff < 25,000 K)."
                )
            elif teff_val >= 25000.0 and xihe_val != 2.0:
                warn_msg = (
                    f"Warning (Line 7): XIHE = {raw_xihe} might be inconsistent with "
                    f"Teff = {raw_teff} K (expected 2 for O-stars, Teff >= 25,000 K)."
                )

        if warn_msg:
            self._mark_warning_field("xihe")
            self._set_status(warn_msg, "warn")
        else:
            ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)

    def _on_xihe_key(self, event=None):
        txt = self.fields["xihe"].get().strip()
        if txt:
            self.xihe_user_modified = True
            self._set_field_role_and_value("xihe", "def")
            self._check_xihe_consistency_live()
        else:
            # Keep user_modified True while actively clearing so Backspace/Delete
            # does not immediately re-insert the automatic Teff suggestion.
            self.xihe_user_modified = True
            self._set_field_role_and_value("xihe", "req")
            self.fields["xihe"].configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)

    def _on_xihe_focus_out(self, event=None):
        txt = self.fields["xihe"].get().strip()
        if not txt:
            self.xihe_user_modified = False
            self._on_teff_changed()
        else:
            self._check_xihe_consistency_live()

    def _on_teff_changed(self, event=None):
        raw_teff = self.fields["teff"].get().strip()
        teff_ent = self.fields["teff"]

        if not raw_teff:
            teff_ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)
            if not self.xihe_user_modified:
                self._set_field_role_and_value("xihe", "req", value="")
            return

        try:
            teff_val = parse_float(raw_teff)
        except ValueError:
            teff_ent.configure(bg=COLOR_ERR_BG, highlightbackground=COLOR_REQ)
            self._set_status(f"Invalid number for Line 4: Teff [K]: '{raw_teff}'.", "err")
            return

        teff_min, teff_max, teff_smin, teff_smax = PARAM_LIMITS["teff"]
        if teff_min is not None and ((teff_smin and teff_val <= teff_min) or (not teff_smin and teff_val < teff_min)):
            op = ">" if teff_smin else ">="
            teff_ent.configure(bg=COLOR_ERR_BG, highlightbackground=COLOR_REQ)
            self._set_status(f"Line 4: Teff [K] must be {op} {teff_min} (got {teff_val}).", "err")
            return
        if teff_max is not None and ((teff_smax and teff_val >= teff_max) or (not teff_smax and teff_val > teff_max)):
            op = "<" if teff_smax else "<="
            teff_ent.configure(bg=COLOR_ERR_BG, highlightbackground=COLOR_REQ)
            self._set_status(f"Line 4: Teff [K] must be {op} {teff_max} (got {teff_val}).", "err")
            return

        # Teff is valid and within configured bounds
        teff_ent.configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)
        self._set_status("Ready.", "info")

        if self.xihe_user_modified:
            self._check_xihe_consistency_live()
            return

        if teff_val < 12000.0:
            xihe_def = "0"
        elif teff_val < 25000.0:
            xihe_def = "1"
        else:
            xihe_def = "2"

        self._set_field_role_and_value("xihe", "def", value=xihe_def)
        self.fields["xihe"].configure(bg="#FFFFFF", highlightbackground=COLOR_ENTRY_BORDER)

    def _apply_defaults(self):
        self._clear_error_highlights()
        defaults = {
            "optneupdate": "T",
            "helone": "T",
            "itlast": "0",
            "optmixed": "0.",
            "tmin": "0.6",
            "vmin": "0.1",
            "vdiv": "0.1",
            "optmod": "F",
            "optlucy": "T",
            "megas": "F",
            "accel": "T",
            "optcmf1": "T",
            "lines": "T",
            "lines_in_model": "T",
            "enatcor": "T",
            "expansion": "F",
            "set_first": "1",
            "set_step": "2",
        }
        for key, val in defaults.items():
            self._set_field_role_and_value(key, "def", value=val)

        self.xihe_user_modified = False
        self._on_teff_changed()
        self._update_dynamic_visibility()
        self._set_status("Default values applied.", "info")

    def _enable_mousewheel(self, event=None):
        if self._mousewheel_active:
            return
        self._mousewheel_active = True
        self.canvas.bind_all("<MouseWheel>", self._on_mousewheel)
        self.canvas.bind_all("<Button-4>", self._on_mousewheel_linux)
        self.canvas.bind_all("<Button-5>", self._on_mousewheel_linux)

    def _disable_mousewheel(self, event=None):
        if not self._mousewheel_active:
            return
        self._mousewheel_active = False
        self.canvas.unbind_all("<MouseWheel>")
        self.canvas.unbind_all("<Button-4>")
        self.canvas.unbind_all("<Button-5>")

    def _on_mousewheel(self, event):
        if event.delta:
            self.canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")

    def _on_mousewheel_linux(self, event):
        if event.num == 4:
            self.canvas.yview_scroll(-1, "units")
        elif event.num == 5:
            self.canvas.yview_scroll(1, "units")

    def clear_all(self, silent=False):
        self._clear_error_highlights()
        for ent in self.fields.values():
            ent.delete(0, tk.END)
        self.xihe_user_modified = False
        self._set_field_role_and_value("xihe", "req", value="")
        self.show_extra_abund_var.set(False)
        self._toggle_extra_abundances()
        self.include_xrays_var.set(False)
        self._toggle_xray_inputs()
        self._update_dynamic_visibility()
        if not silent:
            self._set_status("All fields cleared.", "info")

    def _get(self, key):
        return self.fields[key].get().strip()

    def load_existing_indat(self):
        filepath = filedialog.askopenfilename(
            title="Select Existing INDAT.DAT",
            initialfile="INDAT.DAT",
            filetypes=[("DAT files", "*.DAT *.dat"), ("All files", "*.*")],
        )
        if not filepath:
            return

        try:
            parsed, warnings = parse_indat_file(filepath)
        except Exception as exc:
            self._set_status(f"Error reading {filepath}: {exc}", "err")
            messagebox.showerror("INDAT.DAT Parse Error", f"Could not parse INDAT.DAT:\n{exc}")
            return

        self.clear_all(silent=True)
        self.last_indat_dir = os.path.dirname(os.path.abspath(filepath))

        include_xrays = bool(parsed.pop("include_xrays", False))
        abund_count = parsed.pop("_abund_count", 0)

        for key, val in parsed.items():
            if key in self.fields:
                ent = self.fields[key]
                ent.delete(0, tk.END)
                ent.insert(0, str(val))

        if parsed.get("xihe"):
            self.xihe_user_modified = False
            self._set_field_role_and_value("xihe", "def")
            self._check_xihe_consistency_live()

        if abund_count > 8:
            self.show_extra_abund_var.set(True)
            self._toggle_extra_abundances()

        self.include_xrays_var.set(include_xrays)
        self._toggle_xray_inputs()
        self._update_dynamic_visibility()

        msg = f"Loaded existing INDAT.DAT from {filepath} (model '{parsed.get('modname', '')}')."
        if warnings:
            self._set_status_segments([
                (msg + "\n", "ok"),
                ("Warnings:\n" + "\n".join(f"  - {w}" for w in warnings), "warn"),
            ])
        else:
            self._set_status(msg, "ok")

    def _collect_inputs(self):
        values = {k: ent.get().strip() for k, ent in self.fields.items()}
        values["include_xrays"] = self.include_xrays_var.get()
        return values

    def _validate_and_format(self):
        """
        Run validation and formatting, updating field highlights and status text.
        Returns (lines, warnings) on success, or (None, warnings) if errors exist.
        """
        self._clear_error_highlights()
        values = self._collect_inputs()
        errors, warnings = validate_indat_values(values)

        for field_key, _ in warnings:
            if field_key:
                self._mark_warning_field(field_key)
        for field_key, _ in errors:
            if field_key:
                self._mark_error_field(field_key)

        if errors:
            segments = [
                (f"Validation failed ({len(errors)} error{'s' if len(errors) > 1 else ''}):\n", "err"),
                ("\n".join(f"  {idx}. {msg}" for idx, (_, msg) in enumerate(errors, start=1)), "err"),
            ]
            if warnings:
                segments.append((f"\nWarnings ({len(warnings)}):\n", "warn"))
                segments.append(("\n".join(f"  - {msg}" for _, msg in warnings), "warn"))
            self._set_status_segments(segments)
            messagebox.showerror(
                "Input Validation Errors",
                f"Found {len(errors)} error(s). Please check the highlighted fields and the red message box at the bottom.",
            )
            return None, warnings

        try:
            lines = format_indat_lines(values)
        except Exception as exc:
            self._set_status(f"Formatting error: {exc}", "err")
            messagebox.showerror("Input Error", f"Could not format INDAT.DAT:\n{exc}")
            return None, warnings

        return lines, warnings

    def preview_indat(self):
        lines, warnings = self._validate_and_format()
        if lines is None:
            return

        if warnings:
            self._set_status_segments([
                (f"Preview generated ({len(lines)} lines) with {len(warnings)} warning(s):\n", "ok"),
                ("\n".join(f"  - {msg}" for _, msg in warnings), "warn"),
            ])
        else:
            self._set_status(f"Preview generated ({len(lines)} lines). No errors or warnings.", "ok")

        win = tk.Toplevel(self.root)
        win.title("Preview — INDAT.DAT")
        win.configure(bg=COLOR_HDR_BG)
        win.transient(self.root)

        w = max(560, int(round(680 * self.scale)))
        h = max(400, int(round(480 * self.scale)))
        win.geometry(f"{w}x{h}")

        top_lbl = tk.Label(
            win,
            text=f"Formatted INDAT.DAT Preview ({len(lines)} lines)",
            font=self.font_sec,
            bg=COLOR_HDR_BG,
            fg=COLOR_HDR,
            padx=12,
            pady=8,
        )
        top_lbl.pack(anchor="w")

        txt_frame = tk.Frame(
            win,
            bg=COLOR_CARD_BG,
            highlightbackground=COLOR_CARD_BORDER,
            highlightthickness=1,
            padx=4,
            pady=4,
        )
        txt_frame.pack(fill="both", expand=True, padx=12, pady=(0, 8))

        txt = tk.Text(
            txt_frame,
            wrap="none",
            font=self.font_entry,
            bg=COLOR_CARD_BG,
            fg=COLOR_DEF,
            relief="flat",
            bd=0,
            padx=8,
            pady=6,
        )
        y_scroll = tk.Scrollbar(txt_frame, orient="vertical", command=txt.yview)
        x_scroll = tk.Scrollbar(txt_frame, orient="horizontal", command=txt.xview)
        txt.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)

        y_scroll.pack(side="right", fill="y")
        x_scroll.pack(side="bottom", fill="x")
        txt.pack(side="left", fill="both", expand=True)

        content = "\n".join(lines) + "\n"
        txt.insert("1.0", content)
        txt.configure(state="disabled")

        btn_row = tk.Frame(win, bg=COLOR_HDR_BG, padx=12, pady=8)
        btn_row.pack(fill="x")

        def copy_to_clipboard():
            self.root.clipboard_clear()
            self.root.clipboard_append(content)
            self._set_status("Copied formatted INDAT.DAT preview to clipboard.", "ok")

        tk.Button(
            btn_row,
            text="Close",
            command=win.destroy,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=10,
            pady=3,
        ).pack(side="right", padx=(4, 0))

        tk.Button(
            btn_row,
            text="Copy to Clipboard",
            command=copy_to_clipboard,
            bg="#1D4ED8",
            activebackground="#1E40AF",
            fg="white",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=self.font_btn,
            padx=10,
            pady=4,
        ).pack(side="right")

    def create_model_directory(self):
        modname = self._get("modname")
        if not modname:
            self._set_status("Please enter a Model name in Line 1 before creating a model directory.", "err")
            self._mark_error_field("modname")
            return
        if "'" in modname or '"' in modname:
            self._set_status("Model name must not contain single (') or double (\") quotes.", "err")
            self._mark_error_field("modname")
            return

        default_parent = self.last_indat_dir if self.last_indat_dir else os.getcwd()
        proposed_path = os.path.join(default_parent, modname)

        win = tk.Toplevel(self.root)
        win.title("Create Model Directory")
        win.configure(bg=COLOR_HDR_BG)
        win.transient(self.root)
        win.grab_set()

        w = max(540, int(round(640 * self.scale)))
        h = max(175, int(round(195 * self.scale)))
        win.geometry(f"{w}x{h}")

        lbl = tk.Label(
            win,
            text=f"Model directory to create (for model '{modname}'):",
            font=self.font_sec,
            bg=COLOR_HDR_BG,
            fg=COLOR_HDR,
            padx=12,
            pady=8,
        )
        lbl.pack(anchor="w")

        path_row = tk.Frame(win, bg=COLOR_HDR_BG, padx=12)
        path_row.pack(fill="x", pady=(2, 8))

        path_var = tk.StringVar(value=proposed_path)
        ent_path = tk.Entry(
            path_row,
            textvariable=path_var,
            font=self.font_entry,
            bg="#FFFFFF",
            fg=COLOR_DEF,
            relief="flat",
            bd=2,
            highlightthickness=1,
            highlightbackground=COLOR_ENTRY_BORDER,
            highlightcolor=COLOR_ENTRY_FOCUS,
        )
        ent_path.pack(side="left", fill="x", expand=True, padx=(0, 8))
        ent_path.icursor(tk.END)
        ent_path.focus_set()

        def browse_parent():
            current_val = path_var.get().strip()
            init_dir = os.path.dirname(current_val) if current_val else default_parent
            if not os.path.isdir(init_dir):
                init_dir = default_parent
            chosen_parent = filedialog.askdirectory(
                parent=win,
                title=f"Select Parent Directory for '{modname}'",
                initialdir=init_dir,
            )
            if chosen_parent:
                path_var.set(os.path.join(chosen_parent, modname))

        tk.Button(
            path_row,
            text="Browse Parent...",
            command=browse_parent,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=9,
            pady=3,
        ).pack(side="right")

        btn_row = tk.Frame(win, bg=COLOR_HDR_BG, padx=12, pady=8)
        btn_row.pack(fill="x", side="bottom")

        def confirm_create():
            target_dir = path_var.get().strip()
            if not target_dir:
                messagebox.showerror("Invalid Path", "Please specify a model directory path.", parent=win)
                return

            if os.path.exists(target_dir):
                if os.path.isfile(target_dir):
                    messagebox.showerror(
                        "Path Conflict",
                        f"A file with this name already exists:\n{target_dir}\n\nPlease choose a different directory.",
                        parent=win,
                    )
                    return
                use_existing = messagebox.askyesno(
                    "Directory Already Exists",
                    f"The model directory already exists:\n{target_dir}\n\nKeep using this existing directory?",
                    parent=win,
                )
                if not use_existing:
                    return
                self.last_indat_dir = os.path.dirname(os.path.abspath(target_dir))
                self._set_status(f"Warning: Model directory already exists and was kept: {target_dir}", "warn")
                win.destroy()
                return

            try:
                os.makedirs(target_dir, exist_ok=False)
                self.last_indat_dir = os.path.dirname(os.path.abspath(target_dir))
                self._set_status(f"Created model directory: {target_dir}", "ok")
                win.destroy()
            except Exception as exc:
                messagebox.showerror(
                    "Directory Creation Error",
                    f"Could not create directory '{target_dir}':\n{exc}",
                    parent=win,
                )
                self._set_status(f"Error creating model directory '{target_dir}': {exc}", "err")

        tk.Button(
            btn_row,
            text="Cancel",
            command=win.destroy,
            bg=COLOR_CARD_BG,
            activebackground="#F8FAFC",
            fg=COLOR_HDR,
            relief="solid",
            bd=1,
            cursor="hand2",
            font=self.font_lbl,
            padx=10,
            pady=3,
        ).pack(side="right", padx=(6, 0))

        tk.Button(
            btn_row,
            text="Create Directory",
            command=confirm_create,
            bg="#15803D",
            activebackground="#166534",
            fg="white",
            activeforeground="white",
            relief="flat",
            bd=0,
            cursor="hand2",
            font=self.font_btn,
            padx=11,
            pady=4,
        ).pack(side="right")

    def save_indat(self):
        lines, warnings = self._validate_and_format()
        if lines is None:
            return

        filepath = filedialog.asksaveasfilename(
            title="Save INDAT.DAT",
            initialdir=self.last_indat_dir if self.last_indat_dir else os.getcwd(),
            initialfile="INDAT.DAT",
            defaultextension=".DAT",
            filetypes=[("DAT files", "*.DAT"), ("All files", "*.*")],
        )
        if not filepath:
            return

        with open(filepath, "w", encoding="utf-8") as f:
            for line in lines:
                f.write(line + "\n")

        self.last_indat_dir = os.path.dirname(os.path.abspath(filepath))

        dir_hint = "Note: If required, you can create the model directory using the 'Create Model Directory' button."
        if warnings:
            self._set_status_segments([
                (f"Success: INDAT.DAT saved to {filepath} ({len(lines)} lines) with {len(warnings)} warning(s):\n", "ok"),
                ("\n".join(f"  - {msg}" for _, msg in warnings) + "\n", "warn"),
                (dir_hint, "info"),
            ])
        else:
            self._set_status_segments([
                (f"Success: Validation passed and INDAT.DAT saved to {filepath} ({len(lines)} lines).\n", "ok"),
                (dir_hint, "info"),
            ])


def main():
    enable_windows_dpi_awareness()
    root = tk.Tk()
    IndatGeneratorGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()