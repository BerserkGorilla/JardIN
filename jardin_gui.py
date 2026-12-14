"""JardIN desktop GUI: choose a structure, a method and run the solution.

    python jardin_gui.py            (or the compiled JardIN.exe)

The Run tab holds the input files, the method, verbose and educational
mode; the Advanced tab every other parameter: the command-line options of
main.py (read from main.build_parser, so they stay in step with it) and the
internal parameters of the solver library (main.solver_parameters, passed
as --set NAME=VALUE).  A value left at its default is not passed.

The solution runs in a child process - this program again with --cli, i.e.
main.py - so its output streams into the log and Stop can end it.
"""
from __future__ import annotations

import argparse
import codecs
import ctypes
import os
import queue
import re
import shlex
import subprocess
import sys
import threading
import time
import webbrowser
from pathlib import Path

CLI_FLAG = "--cli"


def resource_dir() -> Path:
    """Where main.py's files are: the PyInstaller bundle, or this folder."""
    return Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent))


# ---------------------------------------------------------------------------
# Child process: main.py with output that streams
# ---------------------------------------------------------------------------

def _unbuffer_c_stdout() -> None:
    """The C library's printf goes to a pipe here, fully buffered by the C
    runtime: switch that off so its lines arrive as they are printed."""
    try:
        if os.name == "nt":
            crt = ctypes.CDLL("ucrtbase")
            crt.__acrt_iob_func.restype = ctypes.c_void_p
            crt.__acrt_iob_func.argtypes = [ctypes.c_uint]
            stdout = crt.__acrt_iob_func(1)
        else:
            crt = ctypes.CDLL(None)
            stdout = ctypes.c_void_p.in_dll(crt, "stdout").value
        crt.setvbuf.argtypes = [ctypes.c_void_p, ctypes.c_char_p,
                                ctypes.c_int, ctypes.c_size_t]
        crt.setvbuf(stdout, None, 4 if os.name == "nt" else 2, 0)  # _IONBF
    except (OSError, AttributeError, ValueError):
        pass


def run_cli(argv: list[str]) -> int:
    for stream in (sys.stdout, sys.stderr):
        if stream is not None:
            try:
                stream.reconfigure(encoding="utf-8", errors="replace",
                                   line_buffering=True)
            except (AttributeError, ValueError):
                pass
    _unbuffer_c_stdout()
    import main
    main.UNBUFFERED_OUTPUT = True  # the solver library's own runtime
    try:
        return main.main(argv)
    except SystemExit as stop:  # argparse errors
        return stop.code if isinstance(stop.code, int) else 1


def child_command(args: list[str]) -> list[str]:
    if getattr(sys, "frozen", False):
        return [sys.executable, CLI_FLAG, *args]
    return [sys.executable, "-u", str(Path(__file__).resolve()), CLI_FLAG,
            *args]


# ---------------------------------------------------------------------------
# Parameter descriptions for the Advanced tab
# ---------------------------------------------------------------------------

# options of the Run tab, or not for the GUI
RUN_TAB = {"help", "cif", "hkl", "method", "backend_dir", "output",
           "educational", "verbose", "threads", "solver_library",
           "overrides", "list_parameters", "cf_algorithm"}

# The method drop-down: label -> (--method value, extra arguments).  The
# charge-flipping iteration (--cf-algorithm) is chosen here, not among the
# advanced parameters.
METHODS = {
    "Direct methods": ("direct", []),
    "Intrinsic phasing": ("intrinsic-phasing", []),
    "Charge flipping (CFA)": ("charge-flipping", ["--cf-algorithm", "cfa"]),
    "Charge flipping (AAR)": ("charge-flipping", ["--cf-algorithm", "aar"]),
}

SECTIONS = [
    ("Starting phases (every method)",
     ["emin", "start_fraction", "trials", "patterson_starts", "seed",
      "q_solving"]),
    ("Intrinsic phasing: dual-space recycling",
     ["ip_cycles", "ip_m", "ip_mask_every", "ip_delete_every", "ip_delete",
      "ip_mask_width", "ip_stop_cycle", "ip_stop_ratio"]),
    ("Charge flipping",
     ["cf_cycles", "cf_delta", "cf_k", "cf_flip_fraction"]),
    ("Free lunch (resolution extension)",
     ["free_lunch", "free_lunch_cycles", "free_lunch_resolution",
      "free_lunch_weight"]),
    ("Symmetry recovery and atom identification",
     ["density_cycles", "q_assign", "similarity"]),
    ("Least-squares refinement",
     ["refine_rounds", "refinement", "refine_cycles"]),
    ("Chemistry check (after structure building)",
     ["check_chemistry"]),
    ("Extra output (data preparation)",
     ["expand_p1", "patterson", "superposition", "superposition_cutoff",
      "remove_origin", "evalues"]),
]

LABELS = {
    "emin": "Minimum |E|",
    "start_fraction": "Starting-set fraction",
    "trials": "Random-start trials",
    "patterson_starts": "Patterson starts",
    "seed": "Random seed",
    "q_solving": "q for solving",
    "ip_cycles": "Cycles per trial",
    "ip_m": "m (m G0 - (m-1) Gc)",
    "ip_mask_every": "Mask every N cycles",
    "ip_delete_every": "Delete every N cycles",
    "ip_delete": "Deleted peaks (%)",
    "ip_mask_width": "Mask Gaussian sigma (A)",
    "ip_stop_cycle": "Early-stop cycle",
    "ip_stop_ratio": "Early-stop CC ratio",
    "cf_cycles": "Most cycles per trial",
    "cf_algorithm": "Algorithm",
    "cf_delta": "delta",
    "cf_k": "k (static delta = k sigma)",
    "cf_flip_fraction": "Fraction flipped (dynamic)",
    "free_lunch": "Free lunch",
    "free_lunch_cycles": "Cycles (direct methods)",
    "free_lunch_resolution": "Extend to d (A)",
    "free_lunch_weight": "Amplitude weight",
    "density_cycles": "Density-modification cycles",
    "q_assign": "q for atom identification",
    "similarity": "Similarity of integrals",
    "refine_rounds": "Minimum rounds",
    "refinement": "Refinement mode",
    "refine_cycles": "Cycles per round",
    "check_chemistry": "Check geometry and elements",
    "expand_p1": "Keep P1-expanded HKL",
    "patterson": "Patterson map (.ccp4)",
    "superposition": "Superposition peak N",
    "superposition_cutoff": "Superposition cutoff",
    "remove_origin": "Remove Patterson origin",
    "evalues": "Write E values",
}

# defaults that depend on the method or another option
AUTO = {
    "q_solving": "1 direct / 0.5 others",
    "density_cycles": "10",
    "refine_cycles": "12 gradient / 6 full",
    "free_lunch_resolution": "d_min / 1.25",
    "free_lunch": "on intrinsic / off direct, CF",
    "cf_delta": "static CFA / dynamic AAR",
    "cf_flip_fraction": "0.85 CFA / 0.9 AAR",
    "superposition": "off",
}

FREE_LUNCH_CHOICES = ("method default", "on", "off")


def short_help(text: str | None) -> str:
    text = re.sub(r"\s+", " ", text or "").strip()
    text = re.sub(r"^with (--method [a-z-]+((, [a-z-]+)* or [a-z-]+)?"
                  r"( and an? [a-z]+ delta)?|the free lunch|"
                  r"--[a-z-]+( --[a-z-]+)?( or --[a-z-]+)?),\s*", "", text)
    # the default has its own column
    text = re.sub(r"\s*\(default [^()]*\)", "", text)
    text = re.sub(r";?\s*default [0-9.]+\s*$", "", text)
    return text[:1].upper() + text[1:]


def number_text(value) -> str:
    if isinstance(value, float):
        return f"{value:g}"
    return str(value)


class Field:
    """One parameter row: how to show it and what it adds to the command."""

    def __init__(self, key, label, kind, default, help_text, flag=None,
                 choices=None, auto=None, internal=False, minimum=None,
                 maximum=None):
        self.key = key            # argparse dest or <group>.<name>
        self.label = label
        self.kind = kind          # int, float, bool, choice, free_lunch,
                                  # optional_int
        self.default = default
        self.help = help_text
        self.flag = flag
        self.choices = choices
        self.auto = auto
        self.internal = internal
        self.minimum = minimum
        self.maximum = maximum
        self.var = None
        self.widgets = []

    # -- value handling --
    def default_text(self) -> str:
        if self.kind == "bool":
            return "on" if self.default else "off"
        if self.kind == "free_lunch":
            return FREE_LUNCH_CHOICES[0]
        if self.default is None:
            return ""
        return number_text(self.default) if self.kind != "choice" \
            else str(self.default)

    def reset(self):
        if self.kind == "bool":
            self.var.set(bool(self.default))
        else:
            self.var.set(self.default_text())

    def changed(self) -> bool:
        try:
            return self.value() is not None
        except ValueError:
            return True

    def value(self):
        """None when at the default; ValueError when not a valid entry."""
        if self.kind == "bool":
            on = bool(self.var.get())
            return None if on == bool(self.default) else on
        text = str(self.var.get()).strip()
        if self.kind in ("choice", "free_lunch"):
            return None if text == self.default_text() else text
        if text == "":
            if self.default is None:
                return None
            raise ValueError(f"{self.label}: a value is needed")
        try:
            number = int(text) if self.kind in ("int", "optional_int") \
                else float(text)
        except ValueError:
            whole = "a whole number" if self.kind != "float" else "a number"
            raise ValueError(f"{self.label}: {text!r} is not {whole}") \
                from None
        if self.minimum is not None and not (
                self.minimum <= number <= self.maximum):
            raise ValueError(f"{self.label}: {text} is outside "
                             f"{self.minimum:g} .. {self.maximum:g}")
        if self.default is not None and number == self.default:
            return None
        return number

    def arguments(self) -> list[str]:
        value = self.value()
        if value is None:
            return []
        if self.internal:
            return ["--set", f"{self.key}={number_text(value)}"]
        if self.kind == "bool":
            return [self.flag]
        if self.kind == "free_lunch":
            return ["--free-lunch" if value == "on" else "--no-free-lunch"]
        return [self.flag, number_text(value)]


def cli_fields(parser: argparse.ArgumentParser) -> dict[str, Field]:
    fields = {}
    for action in parser._actions:
        dest = action.dest
        if dest in RUN_TAB or not action.option_strings:
            continue
        flag = next((o for o in action.option_strings if o.startswith("--")),
                    action.option_strings[0])
        label = LABELS.get(dest, dest.replace("_", " ").capitalize())
        text = short_help(action.help)
        if isinstance(action, argparse.BooleanOptionalAction):
            kind = "free_lunch"
        elif isinstance(action, argparse._StoreTrueAction):
            kind = "bool"
        elif action.choices:
            kind = "choice"
        elif action.nargs == "?":
            kind = "optional_int"
        elif action.type is int:
            kind = "int"
        else:
            kind = "float"
        fields[dest] = Field(dest, label, kind, action.default, text, flag,
                             choices=list(action.choices or []) or None,
                             auto=AUTO.get(dest))
    return fields


def internal_fields(parameters) -> list[tuple[str, list[Field]]]:
    groups: dict[str, list[Field]] = {}
    for p in parameters:
        name = p.key.split(".", 1)[1].replace("_", " ")
        kind = "bool" if p.kind == "flag" else p.kind
        default = bool(p.default) if kind == "bool" else (
            int(p.default) if kind == "int" else p.default)
        groups.setdefault(p.group, []).append(Field(
            p.key, name[:1].upper() + name[1:], kind, default, p.help,
            internal=True, minimum=p.minimum, maximum=p.maximum))
    return list(groups.items())


# ---------------------------------------------------------------------------
# The window
# ---------------------------------------------------------------------------

def run_gui() -> int:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk
    from tkinter.scrolledtext import ScrolledText

    import main

    if os.name == "nt":  # sharp text on scaled displays
        try:
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except (AttributeError, OSError):
            pass

    class App(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title("JardIN - structure solution")
            self.geometry("1040x760")
            self.minsize(820, 560)
            style = ttk.Style(self)
            if "vista" in style.theme_names():
                style.theme_use("vista")
            elif "clam" in style.theme_names():
                style.theme_use("clam")
            style.configure("Hint.TLabel", foreground="#666666")
            style.configure("Section.TLabel", font=("Segoe UI", 10, "bold"))
            style.configure("Changed.TLabel", foreground="#0b57d0",
                            font=("Segoe UI", 9, "bold"))
            self.process = None
            self.reader = None
            self.lines: queue.Queue = queue.Queue()
            self.started = 0.0
            self.result_cif: Path | None = None
            self.steps_dir: Path | None = None

            notebook = ttk.Notebook(self)
            notebook.pack(fill="both", expand=True, padx=8, pady=8)
            run_tab = ttk.Frame(notebook, padding=10)
            advanced_tab = ttk.Frame(notebook, padding=(10, 6))
            notebook.add(run_tab, text="  Run  ")
            notebook.add(advanced_tab, text="  Advanced  ")

            self.library_note = ""
            self.fields: list[Field] = []
            self.sections: list[tuple[str, list[Field]]] = []
            self._collect_fields()
            self._build_run_tab(run_tab)
            self._build_advanced_tab(advanced_tab)
            self.protocol("WM_DELETE_WINDOW", self._on_close)
            self.after(60, self._drain)

        # -- parameters --
        def _collect_fields(self):
            by_dest = cli_fields(main.build_parser())
            placed = set()
            for title, dests in SECTIONS:
                rows = [by_dest[d] for d in dests if d in by_dest]
                placed.update(d for d in dests if d in by_dest)
                if rows:
                    self.sections.append((title, rows))
            rest = [f for d, f in by_dest.items() if d not in placed]
            if rest:
                self.sections.append(("Other options", rest))
            try:
                library = main._load_solver_library(
                    resource_dir() / "backends" / main.SOLVER_LIBRARY_NAME)
                for title, rows in internal_fields(
                        main.solver_parameters(library)):
                    self.sections.append((f"{title}  (internal)", rows))
            except (OSError, AttributeError) as error:
                self.library_note = (
                    f"Internal parameters unavailable: {error}")
            for _, rows in self.sections:
                self.fields.extend(rows)

        # -- Run tab --
        def _build_run_tab(self, tab):
            tab.columnconfigure(1, weight=1)
            self.input_var = tk.StringVar()
            self.hkl_var = tk.StringVar()
            self.output_var = tk.StringVar()
            self.method_var = tk.StringVar(value=next(iter(METHODS)))
            self.verbose_var = tk.BooleanVar(value=False)
            self.educational_var = tk.BooleanVar(value=False)
            cpus = os.cpu_count() or 4
            self.threads_var = tk.StringVar(value=str(min(4, cpus)))

            def file_row(row, label, var, command, hint):
                ttk.Label(tab, text=label).grid(row=row, column=0, sticky="w",
                                                pady=3)
                ttk.Entry(tab, textvariable=var).grid(
                    row=row, column=1, sticky="ew", padx=6)
                ttk.Button(tab, text="Browse...", command=command).grid(
                    row=row, column=2, sticky="ew")
                note = ttk.Label(tab, text=hint, style="Hint.TLabel")
                note.grid(row=row + 1, column=1, sticky="w", padx=6)
                return note

            file_row(0, "Structure file", self.input_var, self._pick_input,
                     "SHELX .ins or CIF (cell, symmetry, SFAC/UNIT)")
            self.hkl_note = file_row(
                2, "Reflections", self.hkl_var, self._pick_hkl,
                "optional: a same-name .hkl next to the structure file is "
                "used")
            self.output_note = file_row(
                4, "Output CIF", self.output_var, self._pick_output,
                "optional: <structure name>_solved.cif")
            self.input_var.trace_add("write", lambda *_: self._update_notes())

            options = ttk.Frame(tab)
            options.grid(row=6, column=0, columnspan=3, sticky="ew",
                         pady=(10, 4))
            ttk.Label(options, text="Method").grid(row=0, column=0,
                                                   sticky="w", padx=(0, 12))
            ttk.Combobox(options, textvariable=self.method_var,
                         values=list(METHODS), state="readonly",
                         width=24).grid(row=0, column=1, columnspan=2,
                                        sticky="w")
            ttk.Checkbutton(options, text="Verbose output (every trial)",
                            variable=self.verbose_var).grid(
                row=1, column=1, sticky="w", pady=(6, 0))
            ttk.Checkbutton(
                options,
                text="Educational mode (record every step for the viewer)",
                variable=self.educational_var).grid(
                row=1, column=2, columnspan=2, sticky="w", padx=12,
                pady=(6, 0))
            ttk.Label(options, text="Threads").grid(row=0, column=4,
                                                    sticky="e", padx=(24, 6))
            ttk.Spinbox(options, from_=1, to=cpus, width=5,
                        textvariable=self.threads_var).grid(
                row=0, column=5, sticky="w")
            ttk.Label(options, text=f"of {cpus}",
                      style="Hint.TLabel").grid(row=0, column=6, sticky="w",
                                                padx=4)

            buttons = ttk.Frame(tab)
            buttons.grid(row=7, column=0, columnspan=3, sticky="ew",
                         pady=(6, 6))
            self.run_button = ttk.Button(buttons, text="Run",
                                         command=self._run)
            self.run_button.pack(side="left")
            self.stop_button = ttk.Button(buttons, text="Stop",
                                          command=self._stop,
                                          state="disabled")
            self.stop_button.pack(side="left", padx=6)
            self.result_button = ttk.Button(
                buttons, text="Show result", command=self._show_result,
                state="disabled")
            self.result_button.pack(side="left", padx=(18, 0))
            self.viewer_button = ttk.Button(
                buttons, text="Open educational viewer",
                command=self._open_viewer, state="disabled")
            self.viewer_button.pack(side="left", padx=6)
            ttk.Button(buttons, text="Clear log",
                       command=lambda: self.log.delete("1.0", "end")).pack(
                side="right")
            self.status = ttk.Label(buttons, text="Ready",
                                    style="Hint.TLabel")
            self.status.pack(side="right", padx=12)

            tab.rowconfigure(8, weight=1)
            self.log = ScrolledText(tab, wrap="none", font=("Consolas", 9),
                                    undo=False, height=20)
            self.log.grid(row=8, column=0, columnspan=3, sticky="nsew")
            self.log.tag_configure("command", foreground="#0b57d0")
            self.log.tag_configure("error", foreground="#b3261e")
            self.log.tag_configure("done", foreground="#146c2e")

        def _pick_input(self):
            path = filedialog.askopenfilename(
                title="Structure file",
                filetypes=[("SHELX or CIF", "*.ins *.res *.cif"),
                           ("All files", "*.*")])
            if path:
                self.input_var.set(path)

        def _pick_hkl(self):
            start = Path(self.input_var.get()).parent \
                if self.input_var.get() else None
            path = filedialog.askopenfilename(
                title="Reflections", initialdir=start,
                filetypes=[("SHELX HKL", "*.hkl"), ("All files", "*.*")])
            if path:
                self.hkl_var.set(path)

        def _pick_output(self):
            source = Path(self.input_var.get()) \
                if self.input_var.get() else None
            path = filedialog.asksaveasfilename(
                title="Output CIF", defaultextension=".cif",
                initialdir=source.parent if source else None,
                initialfile=f"{source.stem}_solved.cif" if source else "",
                filetypes=[("CIF", "*.cif")])
            if path:
                self.output_var.set(path)

        def _update_notes(self):
            text = self.input_var.get().strip()
            if not text:
                return
            source = Path(text)
            hkl = source.with_suffix(".hkl")
            self.hkl_note.configure(
                text=f"optional: found {hkl.name}" if hkl.is_file() else
                "optional: no same-name .hkl found (CIF with reflections?)")
            self.output_note.configure(
                text=f"optional: {source.stem}_solved.cif")

        # -- Advanced tab --
        def _build_advanced_tab(self, tab):
            top = ttk.Frame(tab)
            top.pack(fill="x", pady=(0, 6))
            ttk.Label(top, text="Filter").pack(side="left")
            self.filter_var = tk.StringVar()
            entry = ttk.Entry(top, textvariable=self.filter_var, width=28)
            entry.pack(side="left", padx=6)
            self.only_changed = tk.BooleanVar(value=False)
            ttk.Checkbutton(top, text="Changed only",
                            variable=self.only_changed,
                            command=self._apply_filter).pack(side="left",
                                                             padx=8)
            self.changed_label = ttk.Label(top, text="",
                                           style="Changed.TLabel")
            self.changed_label.pack(side="left", padx=8)
            ttk.Button(top, text="Reset all to defaults",
                       command=self._reset_all).pack(side="right")
            self.filter_var.trace_add("write",
                                      lambda *_: self._apply_filter())

            outer = ttk.Frame(tab)
            outer.pack(fill="both", expand=True)
            canvas = tk.Canvas(outer, highlightthickness=0, borderwidth=0)
            bar = ttk.Scrollbar(outer, orient="vertical",
                                command=canvas.yview)
            canvas.configure(yscrollcommand=bar.set)
            bar.pack(side="right", fill="y")
            canvas.pack(side="left", fill="both", expand=True)
            inner = ttk.Frame(canvas)
            window = canvas.create_window((0, 0), window=inner, anchor="nw")
            inner.bind("<Configure>", lambda e: canvas.configure(
                scrollregion=canvas.bbox("all")))
            self.help_labels = []

            def resize(event):
                canvas.itemconfigure(window, width=event.width)
                # the descriptions wrap at the window's right edge
                if self.help_labels:
                    inner.update_idletasks()
                    left = inner.grid_bbox(3, 0)[0]
                    wrap = max(220, event.width - left - 24)
                    for label in self.help_labels:
                        label.configure(wraplength=wrap)
            canvas.bind("<Configure>", resize)

            def wheel(event):
                canvas.yview_scroll(int(-event.delta / 120) or
                                    (-1 if event.delta > 0 else 1), "units")
            canvas.bind_all("<MouseWheel>", lambda e: wheel(e)
                            if self._in_advanced(e) else None)
            self.advanced_canvas = canvas

            inner.columnconfigure(3, weight=1)
            self.section_rows = []
            row = 0
            if self.library_note:
                ttk.Label(inner, text=self.library_note,
                          style="Hint.TLabel").grid(row=row, column=0,
                                                    columnspan=4, sticky="w")
                row += 1
            for title, fields in self.sections:
                header = ttk.Label(inner, text=title, style="Section.TLabel")
                header.grid(row=row, column=0, columnspan=4, sticky="w",
                            pady=(12, 2))
                rule = ttk.Separator(inner)
                rule.grid(row=row + 1, column=0, columnspan=4, sticky="ew",
                          pady=(0, 4))
                row += 2
                section = [header, rule]
                for field in fields:
                    self._field_row(inner, row, field)
                    row += 1
                self.section_rows.append((section, fields))
            self._refresh_changed()

        def _in_advanced(self, event) -> bool:
            widget = event.widget
            while widget is not None:
                if widget is self.advanced_canvas:
                    return True
                widget = getattr(widget, "master", None)
            return False

        def _field_row(self, parent, row, field: Field):
            label = ttk.Label(parent, text=field.label)
            label.grid(row=row, column=0, sticky="w", padx=(8, 10), pady=1)
            if field.kind == "bool":
                field.var = tk.BooleanVar(value=bool(field.default))
                widget = ttk.Checkbutton(parent, variable=field.var)
            elif field.kind in ("choice", "free_lunch"):
                field.var = tk.StringVar(value=field.default_text())
                values = FREE_LUNCH_CHOICES if field.kind == "free_lunch" \
                    else field.choices
                widget = ttk.Combobox(parent, textvariable=field.var,
                                      values=values, state="readonly",
                                      width=16)
            else:
                field.var = tk.StringVar(value=field.default_text())
                widget = ttk.Entry(parent, textvariable=field.var, width=18)
            widget.grid(row=row, column=1, sticky="w", pady=1)
            default = field.auto if field.default is None or \
                field.kind == "free_lunch" else field.default_text()
            where = field.key if field.internal else field.flag
            if field.minimum is not None and field.kind != "bool":
                where += f"   [{field.minimum:g} .. {field.maximum:g}]"
            hint = ttk.Label(parent, text=f"default {default or 'off'}",
                             style="Hint.TLabel", width=26)
            hint.grid(row=row, column=2, sticky="w", padx=10)
            text = ttk.Label(parent, text=f"{field.help}   ({where})",
                             style="Hint.TLabel", wraplength=440,
                             justify="left")
            text.grid(row=row, column=3, sticky="w", pady=1)
            self.help_labels.append(text)
            field.widgets = [label, widget, hint, text]
            field.var.trace_add("write", lambda *_: self._refresh_changed())

        def _refresh_changed(self):
            changed = 0
            for field in self.fields:
                if field.var is None:
                    continue
                is_changed = field.changed()
                changed += is_changed
                field.widgets[0].configure(
                    style="Changed.TLabel" if is_changed else "TLabel")
            self.changed_label.configure(
                text=f"{changed} changed from the defaults" if changed
                else "")
            if self.only_changed.get():
                self._apply_filter()

        def _apply_filter(self):
            words = self.filter_var.get().lower().split()
            only = self.only_changed.get()
            for section, fields in self.section_rows:
                title = section[0].cget("text").lower()
                shown = 0
                for field in fields:
                    blob = " ".join([title, field.label, field.help,
                                     field.key, field.flag or ""]).lower()
                    show = all(w in blob for w in words) and (
                        not only or field.changed())
                    for widget in field.widgets:
                        if show:
                            widget.grid()
                        else:
                            widget.grid_remove()
                    shown += show
                for widget in section:
                    if shown:
                        widget.grid()
                    else:
                        widget.grid_remove()

        def _reset_all(self):
            for field in self.fields:
                field.reset()

        # -- running --
        def _arguments(self) -> list[str]:
            source = self.input_var.get().strip()
            if not source:
                raise ValueError("Choose a structure file (.ins or .cif).")
            if not Path(source).is_file():
                raise ValueError(f"The structure file does not exist:\n"
                                 f"{source}")
            method, method_args = METHODS[self.method_var.get()]
            args = [source, "--method", method] + method_args
            if self.hkl_var.get().strip():
                args += ["--hkl", self.hkl_var.get().strip()]
            if self.output_var.get().strip():
                args += ["--output", self.output_var.get().strip()]
            try:
                threads = int(self.threads_var.get())
            except ValueError:
                raise ValueError("Threads must be a whole number.") from None
            args += ["--threads", str(max(1, threads))]
            if self.verbose_var.get():
                args.append("--verbose")
            if self.educational_var.get():
                args.append("--educational")
            errors = []
            for field in self.fields:
                try:
                    args += field.arguments()
                except ValueError as error:
                    errors.append(str(error))
            if errors:
                raise ValueError("Advanced parameters:\n" +
                                 "\n".join(errors))
            return args

        def _run(self):
            if self.process is not None:
                return
            try:
                args = self._arguments()
            except ValueError as error:
                messagebox.showerror("JardIN", str(error), parent=self)
                return
            source = Path(args[0])
            hkl = Path(self.hkl_var.get().strip()) \
                if self.hkl_var.get().strip() else source
            self.steps_dir = hkl.with_name(f"{hkl.stem}_steps") \
                if self.educational_var.get() else None
            self.result_cif = None
            self.result_button.configure(state="disabled")
            self.viewer_button.configure(state="disabled")
            shown = " ".join(shlex.quote(a) for a in ["main.py", *args])
            self._append(f"\n$ python {shown}\n", "command")
            flags = subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
            env = dict(os.environ, PYTHONUNBUFFERED="1",
                       PYTHONIOENCODING="utf-8")
            try:
                self.process = subprocess.Popen(
                    child_command(args), stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                    cwd=str(source.parent), bufsize=0, env=env,
                    creationflags=flags)
            except OSError as error:
                self._append(f"Could not start: {error}\n", "error")
                self.process = None
                return
            self.started = time.perf_counter()
            self.run_button.configure(state="disabled")
            self.stop_button.configure(state="normal")
            self.status.configure(text="Running...")
            self.reader = threading.Thread(target=self._read,
                                           args=(self.process,), daemon=True)
            self.reader.start()

        def _read(self, process):
            decoder = codecs.getincrementaldecoder("utf-8")("replace")
            stream = process.stdout
            while True:
                chunk = stream.read(4096)
                if not chunk:
                    break
                self.lines.put(decoder.decode(chunk).replace("\r", ""))
            tail = decoder.decode(b"", final=True)
            if tail:
                self.lines.put(tail)
            self.lines.put((process.wait(),))

        def _drain(self):
            text = []
            finished = None
            try:
                while True:
                    item = self.lines.get_nowait()
                    if isinstance(item, tuple):
                        finished = item[0]
                    else:
                        text.append(item)
            except queue.Empty:
                pass
            if text:
                self._append("".join(text))
            if self.process is not None:
                elapsed = time.perf_counter() - self.started
                self.status.configure(text=f"Running... {elapsed:.0f} s")
            if finished is not None:
                self._finished(finished)
            self.after(60, self._drain)

        def _append(self, text, tag=None):
            at_end = self.log.yview()[1] > 0.999
            for line in text.splitlines(keepends=True):
                line_tag = tag
                if line_tag is None and (
                        re.match(r"\S+\.py: error:|Traceback|\w*Error:",
                                 line)):
                    line_tag = "error"
                match = re.match(r"Final CIF: (.+)$", line.strip())
                if match:
                    self.result_cif = Path(match.group(1))
                self.log.insert("end", line, line_tag or ())
            if at_end:
                self.log.see("end")

        def _finished(self, code):
            elapsed = time.perf_counter() - self.started
            stopped = getattr(self, "_stopping", False)
            self._stopping = False
            self.process = None
            self.run_button.configure(state="normal")
            self.stop_button.configure(state="disabled")
            if stopped:
                message, tag = f"Stopped after {elapsed:.1f} s", "error"
            elif code == 0:
                message, tag = f"Finished in {elapsed:.1f} s", "done"
            else:
                message, tag = (f"Failed (exit code {code}) after "
                                f"{elapsed:.1f} s", "error")
            self.status.configure(text=message)
            self._append(f"--- {message}\n", tag)
            if code == 0 and self.result_cif is not None:
                if not self.result_cif.is_absolute():
                    self.result_cif = Path(self.input_var.get()).parent / \
                        self.result_cif
                self.result_button.configure(state="normal")
            if (code == 0 and self.steps_dir is not None
                    and (self.steps_dir / "steps.json").is_file()):
                self.viewer_button.configure(state="normal")

        def _stop(self):
            if self.process is not None:
                self._stopping = True
                self.process.kill()

        def _show_result(self):
            path = self.result_cif
            if path is None:
                return
            if os.name == "nt":
                subprocess.Popen(["explorer", "/select,", str(path)])
            else:
                webbrowser.open(path.parent.as_uri())

        def _open_viewer(self):
            viewer = resource_dir() / "gui" / "index.html"
            if not viewer.is_file():
                messagebox.showerror("JardIN", f"Viewer not found:\n{viewer}",
                                     parent=self)
                return
            self.clipboard_clear()
            self.clipboard_append(str(self.steps_dir))
            webbrowser.open(viewer.as_uri())
            messagebox.showinfo(
                "Educational viewer",
                "The viewer opens in your browser. Click 'Open steps folder' "
                "and choose:\n\n"
                f"{self.steps_dir}\n\n(The path is on the clipboard.)",
                parent=self)

        def _on_close(self):
            if self.process is not None:
                if not messagebox.askyesno(
                        "JardIN", "A solution is running. Stop it and quit?",
                        parent=self):
                    return
                self._stop()
            self.destroy()

    App().mainloop()
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == CLI_FLAG:
        raise SystemExit(run_cli(sys.argv[2:]))
    raise SystemExit(run_gui())
