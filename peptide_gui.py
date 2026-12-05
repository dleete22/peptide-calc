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
        self._build()
        self.update_idletasks()                       # never let content be wider than the window
        self.minsize(self.winfo_reqwidth(), 560)
        self.geometry(f"{max(1100, self.winfo_reqwidth())}x840")
        for f in files or []:
            self._add_file(f)

    # ---------- layout ----------
    def _build(self):
        pad = {"padx": 10, "pady": 4}

        top = ttk.LabelFrame(self, text="1. Input files")
        top.pack(fill="x", **pad)
        self.listbox = tk.Listbox(top, height=4, activestyle="none")
        self.listbox.pack(side="left", fill="both", expand=True, padx=(8, 4), pady=8)
        btns = ttk.Frame(top)
        btns.pack(side="right", padx=8, pady=8)
        ttk.Button(btns, text="Add files…", command=self.add_files).pack(fill="x")
        ttk.Button(btns, text="Remove selected", command=self.remove_selected).pack(fill="x", pady=(4, 0))
        ttk.Button(btns, text="Clear", command=self.clear_files).pack(fill="x", pady=(4, 0))

        flt = ttk.LabelFrame(self, text="2. Filters (leave blank for no limit)")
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

        ag = ttk.LabelFrame(self, text="Known antigen list, e.g. cancer-testis antigens (optional)")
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
        run.pack(fill="x", **pad)
        run.columnconfigure(1, weight=1)
        ttk.Button(run, text="3. Calculate", command=self.run).grid(row=0, column=0, sticky="w")
        self.status = tk.StringVar(value="Add one or more files to begin.")
        ttk.Label(run, textvariable=self.status, wraplength=420, justify="left").grid(
            row=0, column=1, sticky="w", padx=12)
        ttk.Button(run, text="Save table as CSV…", command=self.save_csv).grid(row=0, column=2, padx=(6, 6))
        ttk.Button(run, text="Save plots…", command=self.save_plot).grid(row=0, column=3, sticky="e")

        self.tabs = ttk.Notebook(self)
        self.tabs.pack(fill="both", expand=True, padx=10, pady=(4, 10))
        table_tab, summary_tab, plot_tab = ttk.Frame(self.tabs), ttk.Frame(self.tabs), ttk.Frame(self.tabs)
        self.tabs.add(table_tab, text="Table")
        self.tabs.add(summary_tab, text="Summary")
        self.tabs.add(plot_tab, text="Plots")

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

    # ---------- files ----------
    def add_files(self):
        paths = filedialog.askopenfilenames(
            title="Choose peptide files",
            filetypes=[("Peptide tables", "*.txt *.csv *.tsv"), ("All files", "*.*")])
        for p in paths:
            self._add_file(p)

    def _add_file(self, path):
        if path and path not in self.files:
            self.files.append(path)
            self.listbox.insert("end", path)
            self.status.set(f"{len(self.files)} file(s) ready. Press Calculate.")

    def remove_selected(self):
        for i in reversed(self.listbox.curselection()):
            self.listbox.delete(i)
            del self.files[i]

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
            messagebox.showerror("Cannot calculate", str(e))
            return
        res = self.result
        rows = res["rows"]
        self.fill_table(rows)
        self.show_summary(res)
        self.show_plot(rows)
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
            self.tree.column(c, width=max(70, min(260, len(c) * 11)), anchor="w")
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
        self.summary.configure(state="normal")
        self.summary.delete("1.0", "end")
        self.summary.insert("1.0", "\n".join(lines))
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
