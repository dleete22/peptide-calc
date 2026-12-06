#!/usr/bin/env python3
"""Peptide Calculator: a desktop window around peptide_calc.

Run with:  python3 peptide_gui.py

Pick one or more files (MaxQuant peptides.txt, PEAKS exports, plain lists), optionally set
filters, press Calculate, then look at the table, summary and plots or save the results.
Uses only Python's built-in tkinter (plus matplotlib for the plots tab, if installed).
"""
import os
import sys
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graphs as gr
import peptide_calc as pc

# label, filter name, whether it needs PEAKS input
FILTER_ROWS = [
    ("Length (residues)", "length", False),
    ("Mass (Da)", "mass", False),
    ("Charge at pH 7", "charge", False),
    ("GRAVY", "gravy", False),
    ("Isoelectric point (pI)", "pI", False),
    ("PEAKS score (-10lgP)", "score", True),
    ("PEAKS PSM count", "psm_count", True),
]


class App(tk.Tk):
    def __init__(self, files=None):
        super().__init__()
        self.title("Peptide Calculator")
        self.geometry("1080x760")
        self.minsize(800, 560)
        self.files = []
        self.result = None
        self.filter_vars = {}
        self.graph_vars = {}
        self.graph_figure = None
        self._graph_job = None
        self._build()
        self.update_idletasks()                       # never let content be wider than the window
        self.minsize(self.winfo_reqwidth(), 560)
        self.geometry(f"{max(1100, self.winfo_reqwidth())}x840")
        for f in files or []:
            self._add_file(f)

    # ---------- layout ----------
    def _build(self):
        pad = {"padx": 10, "pady": 4}

        self.settings = ttk.Frame(self)
        self.settings.pack(fill="x")
        top = ttk.LabelFrame(self.settings, text="1. Input files")
        top.pack(fill="x", **pad)
        self.listbox = tk.Listbox(top, height=4, activestyle="none")
        self.listbox.pack(side="left", fill="both", expand=True, padx=(8, 4), pady=8)
        btns = ttk.Frame(top)
        btns.pack(side="right", padx=8, pady=8)
        ttk.Button(btns, text="Add files…", command=self.add_files).pack(fill="x")
        ttk.Button(btns, text="Remove selected", command=self.remove_selected).pack(fill="x", pady=(4, 0))
        ttk.Button(btns, text="Clear", command=self.clear_files).pack(fill="x", pady=(4, 0))

        flt = ttk.LabelFrame(self.settings, text="2. Filters (leave blank for no limit)")
        flt.pack(fill="x", **pad)
        ttk.Label(flt, text="Min").grid(row=0, column=1)
        ttk.Label(flt, text="Max").grid(row=0, column=2)
        for i, (label, name, peaks_only) in enumerate(FILTER_ROWS, start=1):
            ttk.Label(flt, text=label).grid(row=i, column=0, sticky="w", padx=(8, 12), pady=1)
            lo, hi = tk.StringVar(), tk.StringVar()
            self.filter_vars[name] = (lo, hi)
            tk.Entry(flt, textvariable=lo, width=10, relief="solid", bd=1).grid(row=i, column=1, padx=2, pady=1)
            tk.Entry(flt, textvariable=hi, width=10, relief="solid", bd=1).grid(row=i, column=2, padx=2, pady=1)
            if peaks_only:
                ttk.Label(flt, text="PEAKS input only", foreground="#777").grid(row=i, column=3, sticky="w", padx=8)
        presets = ttk.Frame(flt)
        presets.grid(row=1, column=4, rowspan=3, padx=20, sticky="n")
        ttk.Button(presets, text="MHC class I: length 8–11", command=self.preset_class_i).pack(fill="x")
        ttk.Button(presets, text="Reset filters", command=self.reset_filters).pack(fill="x", pady=(4, 0))

        ag = ttk.LabelFrame(self.settings, text="Known antigen list, e.g. cancer-testis antigens (optional)")
        ag.pack(fill="x", **pad)
        ag.columnconfigure(0, weight=1)
        self.antigen_path = tk.StringVar()
        self.antigens_only = tk.BooleanVar(value=False)
        self.antigens_specific = tk.BooleanVar(value=False)
        tk.Entry(ag, textvariable=self.antigen_path, relief="solid", bd=1).grid(
            row=0, column=0, sticky="ew", padx=(8, 4), pady=6)
        ttk.Button(ag, text="Choose list…", command=self.choose_antigens).grid(row=0, column=1, padx=2)
        ttk.Button(ag, text="Clear", command=lambda: self.antigen_path.set("")).grid(row=0, column=2, padx=(2, 8))
        ttk.Checkbutton(ag, text="Only show peptides that match the list", variable=self.antigens_only).grid(
            row=1, column=0, columnspan=3, sticky="w", padx=8)
        ttk.Checkbutton(ag, text="...and only if not also assigned to other proteins (specific)",
                        variable=self.antigens_specific).grid(row=2, column=0, columnspan=3, sticky="w", padx=8, pady=(0, 6))

        run = ttk.Frame(self)
        self.run_row = run
        run.pack(fill="x", **pad)
        run.columnconfigure(1, weight=1)
        ttk.Button(run, text="3. Calculate", command=self.run).grid(row=0, column=0, sticky="w")
        self.status = tk.StringVar(value="Add one or more files to begin.")
        ttk.Label(run, textvariable=self.status, wraplength=420, justify="left").grid(
            row=0, column=1, sticky="w", padx=12)
        ttk.Button(run, text="Save table as CSV…", command=self.save_csv).grid(row=0, column=2, padx=(6, 6))
        ttk.Button(run, text="Save plots…", command=self.save_plot).grid(row=0, column=3, sticky="e")
        self.toggle_btn = ttk.Button(run, text="Hide settings ▲", command=self.toggle_settings)
        self.toggle_btn.grid(row=0, column=4, padx=(6, 0))

        self.tabs = ttk.Notebook(self)
        self.tabs.pack(fill="both", expand=True, padx=10, pady=(4, 10))
        self.tabs.bind("<<NotebookTabChanged>>", self._tab_changed)
        table_tab, summary_tab, plot_tab = ttk.Frame(self.tabs), ttk.Frame(self.tabs), ttk.Frame(self.tabs)
        self.tabs.add(table_tab, text="Table")
        self.tabs.add(summary_tab, text="Summary")
        self.tabs.add(plot_tab, text="Plots")
        graph_tab = ttk.Frame(self.tabs)
        self.tabs.add(graph_tab, text="Graph")
        self._build_graph_tab(graph_tab)

        self.tree = ttk.Treeview(table_tab, show="headings")
        ys = ttk.Scrollbar(table_tab, orient="vertical", command=self.tree.yview)
        xs = ttk.Scrollbar(table_tab, orient="horizontal", command=self.tree.xview)
        self.tree.configure(yscrollcommand=ys.set, xscrollcommand=xs.set)
        self.tree.grid(row=0, column=0, sticky="nsew")
        ys.grid(row=0, column=1, sticky="ns")
        xs.grid(row=1, column=0, sticky="ew")
        table_tab.rowconfigure(0, weight=1)
        table_tab.columnconfigure(0, weight=1)

        self.summary = tk.Text(summary_tab, wrap="word", font=("Menlo", 12), state="disabled", padx=10, pady=10)
        self.summary.pack(fill="both", expand=True)
        self.plot_holder = ttk.Frame(plot_tab)
        self.plot_holder.pack(fill="both", expand=True)
        self.canvas = None
        self.figure = None

    def toggle_settings(self, show=None):
        """Show or hide sections 1-2 and the antigen list, to give the results more room."""
        show = (not self.settings.winfo_ismapped()) if show is None else show
        if show and not self.settings.winfo_ismapped():
            self.settings.pack(fill="x", before=self.run_row)
        elif not show and self.settings.winfo_ismapped():
            self.settings.pack_forget()
        self.toggle_btn.configure(text="Hide settings ▲" if show else "Show settings ▼")

    def _tab_changed(self, _event=None):
        # The graph needs the room: collapse the settings when the Graph tab opens on a short window.
        if self.tabs.index("current") == 3 and self.winfo_height() < 1000:
            self.toggle_settings(False)

    # ---------- graph tab ----------
    FONTS = ["Arial", "Helvetica", "Times New Roman", "Courier New", "DejaVu Sans"]
    GRAPH_DEFAULTS = {
        "kind": "histogram", "value": "length", "group": "(none)", "bins": "", "bin_width": "",
        "y_mode": "Count", "whiskers": gr.WHISKERS["tukey"][0], "show_points": True, "show_mean": False,
        "title": "", "xlabel": "", "ylabel": "", "xmin": "", "xmax": "", "ymin": "", "ymax": "",
        "log_x": False, "log_y": False, "grid": False, "style": "Prism", "palette": "Prism", "alpha": "0.8",
        "font_family": "Arial", "font_size": "12", "line_width": "1.5", "point_size": "14",
        "width": "5", "height": "4", "dpi": "300",
    }

    def _build_graph_tab(self, tab):
        for key, default in self.GRAPH_DEFAULTS.items():
            var = tk.BooleanVar(value=default) if isinstance(default, bool) else tk.StringVar(value=default)
            var.trace_add("write", lambda *_: self._schedule_graph())
            self.graph_vars[key] = var
        V = self.graph_vars

        outer = ttk.Frame(tab)
        outer.pack(side="left", fill="y", padx=(0, 6))
        cv = tk.Canvas(outer, width=330, highlightthickness=0)
        sb = ttk.Scrollbar(outer, orient="vertical", command=cv.yview)
        panel = ttk.Frame(cv)
        panel.bind("<Configure>", lambda e: cv.configure(scrollregion=cv.bbox("all")))
        cv.create_window((0, 0), window=panel, anchor="nw")
        cv.configure(yscrollcommand=sb.set)
        cv.pack(side="left", fill="y")
        sb.pack(side="right", fill="y")
        cv.bind("<Enter>", lambda e: cv.bind_all("<MouseWheel>", lambda ev: cv.yview_scroll(int(-1 * ev.delta), "units")))
        cv.bind("<Leave>", lambda e: cv.unbind_all("<MouseWheel>"))

        def section(title):
            f = ttk.LabelFrame(panel, text=title)
            f.pack(fill="x", padx=4, pady=3)
            f.columnconfigure(1, weight=1)
            return f

        def row(parent, r, label, widget):
            ttk.Label(parent, text=label).grid(row=r, column=0, sticky="w", padx=(6, 6), pady=1)
            widget.grid(row=r, column=1, sticky="ew", padx=(0, 6), pady=1)
            return widget

        def entry(parent, key, width=10):
            return tk.Entry(parent, textvariable=V[key], width=width, relief="solid", bd=1)

        def combo(parent, key, values):
            return ttk.Combobox(parent, textvariable=V[key], values=values, state="readonly", width=18)

        s = section("Graph")
        kinds = ttk.Frame(s)
        kinds.grid(row=0, column=0, columnspan=2, sticky="w", padx=6, pady=2)
        ttk.Radiobutton(kinds, text="Histogram", value="histogram", variable=V["kind"]).pack(side="left")
        ttk.Radiobutton(kinds, text="Box plot", value="box", variable=V["kind"]).pack(side="left", padx=12)
        self.value_combo = row(s, 1, "Plot", combo(s, "value", list(gr.NUMERIC_FIELDS)))
        self.group_combo = row(s, 2, "Group by", combo(s, "group", ["(none)"]))

        self.hist_widgets = []
        s = section("Histogram")
        self.hist_widgets += [row(s, 0, "Bins (blank = auto)", entry(s, "bins")),
                              row(s, 1, "Bin width (blank = auto)", entry(s, "bin_width")),
                              row(s, 2, "Y axis", combo(s, "y_mode", ["Count", "Percent"]))]
        self.box_widgets = []
        s = section("Box plot")
        self.box_widgets += [row(s, 0, "Whiskers", combo(s, "whiskers", [v[0] for v in gr.WHISKERS.values()])),
                             ttk.Checkbutton(s, text="Show individual points", variable=V["show_points"]),
                             ttk.Checkbutton(s, text='Show mean (+)', variable=V["show_mean"])]
        self.box_widgets[1].grid(row=1, column=0, columnspan=2, sticky="w", padx=6)
        self.box_widgets[2].grid(row=2, column=0, columnspan=2, sticky="w", padx=6)

        s = section("Labels (blank = automatic)")
        row(s, 0, "Title", entry(s, "title", 22))
        row(s, 1, "X axis", entry(s, "xlabel", 22))
        row(s, 2, "Y axis", entry(s, "ylabel", 22))

        s = section("Axes (blank = automatic)")
        for i, (label, key) in enumerate([("X min", "xmin"), ("X max", "xmax"), ("Y min", "ymin"), ("Y max", "ymax")]):
            row(s, i, label, entry(s, key))
        ttk.Checkbutton(s, text="Log X", variable=V["log_x"]).grid(row=4, column=0, sticky="w", padx=6)
        ttk.Checkbutton(s, text="Log Y", variable=V["log_y"]).grid(row=4, column=1, sticky="w")
        ttk.Checkbutton(s, text="Grid lines", variable=V["grid"]).grid(row=5, column=0, sticky="w", padx=6)

        s = section("Appearance")
        row(s, 0, "Style", combo(s, "style", ["Prism", "Default"]))
        row(s, 1, "Colors", combo(s, "palette", list(gr.PALETTES)))
        row(s, 2, "Opacity (0-1)", entry(s, "alpha"))
        row(s, 3, "Font", combo(s, "font_family", self.FONTS))
        row(s, 4, "Font size", entry(s, "font_size"))
        row(s, 5, "Line width", entry(s, "line_width"))
        row(s, 6, "Point size", entry(s, "point_size"))

        s = section("Export")
        row(s, 0, "Width (inches)", entry(s, "width"))
        row(s, 1, "Height (inches)", entry(s, "height"))
        row(s, 2, "Resolution (dpi)", entry(s, "dpi"))
        ttk.Button(s, text="Save graph…  (PNG, SVG, PDF, TIFF)", command=self.save_graph_file).grid(
            row=3, column=0, columnspan=2, sticky="ew", padx=6, pady=(4, 2))
        ttk.Button(s, text="Reset all settings", command=self.reset_graph).grid(
            row=4, column=0, columnspan=2, sticky="ew", padx=6, pady=(2, 6))

        right = ttk.Frame(tab)
        right.pack(side="left", fill="both", expand=True)
        self.graph_msg = tk.StringVar(value="Press Calculate, then choose what to graph.")
        ttk.Label(right, textvariable=self.graph_msg, wraplength=600, justify="left").pack(anchor="w", padx=6, pady=4)
        self.graph_holder = ttk.Frame(right)
        self.graph_holder.pack(fill="both", expand=True)
        V["kind"].trace_add("write", lambda *_: self._sync_graph_kind())
        self._sync_graph_kind()

    def _sync_graph_kind(self):
        box = self.graph_vars["kind"].get() == "box"
        for w in self.hist_widgets:
            w.configure(state="disabled" if box else ("readonly" if isinstance(w, ttk.Combobox) else "normal"))
        for w in self.box_widgets:
            w.configure(state="normal" if box else "disabled") if not isinstance(w, ttk.Combobox) else \
                w.configure(state="readonly" if box else "disabled")

    def _num(self, key, label, cast=float, blank_ok=True):
        text = self.graph_vars[key].get().strip()
        if text == "":
            if blank_ok:
                return None
            raise ValueError(f"{label} cannot be blank.")
        try:
            return cast(text)
        except ValueError:
            kind = "a whole number" if cast is int else "a number"
            raise ValueError(f"{label}: '{text}' is not {kind}.")

    def graph_settings(self):
        """Read the controls into a GraphSettings; raises ValueError with a readable message."""
        V = self.graph_vars
        whisker_key = next((k for k, v in gr.WHISKERS.items() if v[0] == V["whiskers"].get()), "tukey")
        group = V["group"].get()
        return gr.GraphSettings(
            kind=V["kind"].get(), value=V["value"].get(), group="" if group == "(none)" else group,
            title=V["title"].get(), xlabel=V["xlabel"].get(), ylabel=V["ylabel"].get(),
            bins=self._num("bins", "Bins", int), bin_width=self._num("bin_width", "Bin width"),
            y_mode="percent" if V["y_mode"].get() == "Percent" else "count", whiskers=whisker_key,
            show_points=V["show_points"].get(), show_mean=V["show_mean"].get(),
            log_x=V["log_x"].get(), log_y=V["log_y"].get(),
            xmin=self._num("xmin", "X min"), xmax=self._num("xmax", "X max"),
            ymin=self._num("ymin", "Y min"), ymax=self._num("ymax", "Y max"),
            style=V["style"].get().lower(), palette=V["palette"].get(), alpha=self._num("alpha", "Opacity", blank_ok=False),
            grid=V["grid"].get(), font_family=V["font_family"].get(),
            font_size=self._num("font_size", "Font size", blank_ok=False),
            line_width=self._num("line_width", "Line width", blank_ok=False),
            point_size=self._num("point_size", "Point size", blank_ok=False),
            width=self._num("width", "Width", blank_ok=False), height=self._num("height", "Height", blank_ok=False))

    def update_graph_choices(self):
        """After Calculate: offer only the columns this result actually has."""
        rows = self.result["rows"]
        numeric = gr.numeric_columns(rows)
        groups = ["(none)"] + gr.group_columns(rows)
        self.value_combo.configure(values=numeric)
        self.group_combo.configure(values=groups)
        if self.graph_vars["value"].get() not in numeric:
            self.graph_vars["value"].set(numeric[0])
        if self.graph_vars["group"].get() not in groups:
            self.graph_vars["group"].set("(none)")

    def _schedule_graph(self):
        """Redraw shortly after the last change, so typing in a box does not redraw on every key."""
        if self._graph_job:
            self.after_cancel(self._graph_job)
        self._graph_job = self.after(250, self.draw_graph)

    def draw_graph(self):
        self._graph_job = None
        if not self.result:
            return
        try:
            import matplotlib  # noqa: F401
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        except ImportError:
            self.graph_figure = None
            self.graph_msg.set("Install matplotlib to draw graphs:  pip install matplotlib")
            return
        try:
            fig = gr.make_graph(self.result["rows"], self.graph_settings())
        except ValueError as e:
            self.graph_msg.set(f"Cannot draw this graph: {e}")
            return
        self.graph_msg.set("")
        self.graph_figure = fig
        for w in self.graph_holder.winfo_children():
            w.destroy()
        canvas = FigureCanvasTkAgg(fig, master=self.graph_holder)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)

    def save_graph_file(self):
        if not self.result:
            messagebox.showinfo("Nothing to save", "Press Calculate first.")
            return
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            messagebox.showerror("Cannot save graph", "Install matplotlib to save graphs:  pip install matplotlib")
            return
        try:
            settings = self.graph_settings()
            dpi = self._num("dpi", "Resolution", int, blank_ok=False)
            if dpi < 50:
                raise ValueError("Resolution must be at least 50 dpi.")
            fig = gr.make_graph(self.result["rows"], settings)       # fresh figure at the export size
        except ValueError as e:
            messagebox.showerror("Cannot save graph", str(e))
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".png", initialfile="graph.png",
            filetypes=[("PNG image", "*.png"), ("SVG (editable vector)", "*.svg"), ("PDF", "*.pdf"), ("TIFF", "*.tif")])
        if not path:
            return
        try:
            gr.save_graph(fig, path, dpi)
        except (ValueError, OSError) as e:
            messagebox.showerror("Cannot save graph", str(getattr(e, "strerror", None) or e))
            return
        self.status.set(f"Saved graph to {path}")

    def reset_graph(self):
        keep = {k: self.graph_vars[k].get() for k in ("value", "group")}
        for key, default in self.GRAPH_DEFAULTS.items():
            self.graph_vars[key].set(default)
        for k, v in keep.items():
            self.graph_vars[k].set(v)

    # ---------- files ----------
    def add_files(self):
        paths = filedialog.askopenfilenames(
            title="Choose peptide files",
            filetypes=[("Peptide tables", "*.txt *.csv *.tsv"), ("All files", "*.*")])
        for p in paths:
            self._add_file(p)

    def _add_file(self, path):
        path = os.path.abspath(path) if path else path   # the app may start in a different folder
        if path and path not in self.files:
            self.files.append(path)
            self.listbox.insert("end", path)
            self.status.set(f"{len(self.files)} file(s) ready. Press Calculate.")

    def remove_selected(self):
        for i in reversed(self.listbox.curselection()):
            self.listbox.delete(i)
            del self.files[i]
        if not self.files:
            self.status.set("Add one or more files to begin.")
        else:
            self.status.set(f"{len(self.files)} file(s) ready. Press Calculate.")

    def clear_files(self):
        self.listbox.delete(0, "end")
        self.files.clear()
        self.status.set("Add one or more files to begin.")

    # ---------- filters ----------
    def preset_class_i(self):
        self.filter_vars["length"][0].set("8")
        self.filter_vars["length"][1].set("11")

    def reset_filters(self):
        for lo, hi in self.filter_vars.values():
            lo.set("")
            hi.set("")

    def build_filters(self):
        filters = []
        for label, name, _ in FILTER_ROWS:
            lo, hi = (v.get().strip() for v in self.filter_vars[name])
            if lo or hi:
                for bound in (lo, hi):
                    try:
                        float(bound or 0)
                    except ValueError:
                        raise ValueError(f"{label}: '{bound}' is not a number.")
                try:
                    filters.append(pc.parse_filter(f"{name}={lo}:{hi}"))
                except ValueError as e:
                    raise ValueError(f"{label}: {e}")
        return filters

    def choose_antigens(self):
        path = filedialog.askopenfilename(
            title="Choose a list of known antigens",
            filetypes=[("Antigen list or FASTA", "*.txt *.csv *.tsv *.fasta *.fa *.faa"), ("All files", "*.*")])
        if path:
            self.antigen_path.set(path)

    # ---------- run ----------
    def run(self):
        if not self.files:
            messagebox.showinfo("No files", "Add at least one input file first.")
            return
        try:
            filters = self.build_filters()
            self.status.set("Calculating…")
            self.update_idletasks()
            self.result = pc.analyze(self.files, filters, self.antigen_path.get().strip() or None,
                                     self.antigens_only.get(), self.antigens_specific.get())
        except (ValueError, pc.PeptideError) as e:
            self.status.set("Nothing to show.")
            self.result = None                          # do not leave the previous run's table on screen
            self.tree.delete(*self.tree.get_children())
            self.show_summary_text("")
            for holder in (self.plot_holder, self.graph_holder):
                for w in holder.winfo_children():
                    w.destroy()
            self.canvas = self.figure = self.graph_figure = None
            messagebox.showerror("Cannot calculate", str(e))
            return
        res = self.result
        rows = res["rows"]
        self.fill_table(rows)
        self.show_summary(res)
        self.show_plot(rows)
        self.update_graph_choices()
        self.draw_graph()
        kept = f"{len(rows)} of {res['total']}" if res["filter_text"] else f"{len(rows)}"
        self.status.set(f"{kept} peptides shown (from {res['input_rows']} input rows).")
        self.tabs.select(0)

    def fill_table(self, rows):
        cols = list(rows[0])
        for r in rows:
            cols += [k for k in r if k not in cols]
        self.columns = cols
        self.tree.delete(*self.tree.get_children())
        self.tree["columns"] = cols
        for c in cols:
            self.tree.heading(c, text=c, command=lambda c=c: self.sort_by(c, False))
            longest = max((len(str(r.get(c, ""))) for r in rows[:500]), default=0)
            self.tree.column(c, width=max(70, min(300, max(len(c) * 11, longest * 9 + 12))), anchor="w", stretch=False)
        for r in rows:
            self.tree.insert("", "end", values=[r.get(c, "") for c in cols])

    def sort_by(self, col, reverse):
        items = [(self.tree.set(k, col), k) for k in self.tree.get_children("")]
        try:
            items.sort(key=lambda t: float(t[0]), reverse=reverse)
        except ValueError:
            items.sort(key=lambda t: t[0], reverse=reverse)
        for i, (_, k) in enumerate(items):
            self.tree.move(k, "", i)
        self.tree.heading(col, command=lambda: self.sort_by(col, not reverse))

    def show_summary(self, res):
        lines = list(res["notes"]) + [""]
        if res["filter_text"]:
            lines += [f"Filters: {res['filter_text']}",
                      f"Kept {len(res['rows'])} of {res['total']} peptides", ""]
        lines.append(pc.summarize(res["rows"]))
        if res["antigens"]:
            lines += ["", pc.antigen_text(res["antigens"])]
        if res["skipped"]:
            lines += ["", f"Skipped {len(res['skipped'])} sequences with non-standard residues: "
                          + ", ".join(res["skipped"][:10]) + (" …" if len(res["skipped"]) > 10 else "")]
        self.show_summary_text("\n".join(lines))

    def show_summary_text(self, text):
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", text)
        self.summary.configure(state="disabled")

    def show_plot(self, rows):
        for w in self.plot_holder.winfo_children():
            w.destroy()
        try:
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        except ImportError:
            ttk.Label(self.plot_holder, text="Install matplotlib to see plots:  pip install matplotlib").pack(pady=40)
            self.figure = None
            return
        self.figure = pc.make_figure(rows)
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.plot_holder)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    # ---------- save ----------
    def save_csv(self):
        if not self.result:
            messagebox.showinfo("Nothing to save", "Press Calculate first.")
            return
        path = filedialog.asksaveasfilename(defaultextension=".csv", initialfile="peptide_properties.csv",
                                            filetypes=[("CSV", "*.csv")])
        if path:
            try:
                pc.write_csv(self.result["rows"], path)
            except OSError as e:
                messagebox.showerror("Cannot save", f"Could not write {path}: {e.strerror}")
                return
            self.status.set(f"Saved {len(self.result['rows'])} rows to {path}")

    def save_plot(self):
        if not self.figure:
            messagebox.showinfo("Nothing to save", "Press Calculate first (and install matplotlib for plots).")
            return
        path = filedialog.asksaveasfilename(defaultextension=".png", initialfile="peptide_plots.png",
                                            filetypes=[("PNG image", "*.png")])
        if path:
            try:
                self.figure.savefig(path, dpi=150)
            except OSError as e:
                messagebox.showerror("Cannot save", f"Could not write {path}: {e.strerror}")
                return
            self.status.set(f"Saved plots to {path}")


def main():
    App(files=sys.argv[1:]).mainloop()


if __name__ == "__main__":
    main()
