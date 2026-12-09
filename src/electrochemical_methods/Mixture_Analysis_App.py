"""Tk interface for the reference-based DPV mixture analysis."""

from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

if __package__:
    from .Analysis_Mixture import load_traces, fit_mixture, plot_mixture, save_mixture, write_demo
else:
    from Analysis_Mixture import load_traces, fit_mixture, plot_mixture, save_mixture, write_demo


class MixtureAnalysisApp:
    BACKGROUNDS = {
        "Measured blank": "blank",
        "Already background corrected": "none",
        "Endpoint line (estimate)": "endpoints",
    }

    def __init__(self, master):
        self.master = master
        self.traces = {}
        self.result = None
        self.canvas = None
        self.figure = None
        self.demo_directory = None
        master.title("EASI - Mixture Analysis")
        master.geometry("1100x780")
        master.minsize(1020, 760)
        master.protocol("WM_DELETE_WINDOW", self.close)

        outer = ttk.Frame(master, padding=12)
        outer.pack(fill="both", expand=True)
        ttk.Label(outer, text="Separate two overlapping DPV responses", font=("Segoe UI", 15, "bold")).pack(anchor="w")
        ttk.Label(outer, text="Use positive oxidation DPV responses measured at the same pH, buffer, electrode and pulse settings.\n"
                  "This mode fits pure-compound reference shapes. It does not identify unknown compounds.",
                  wraplength=1000).pack(anchor="w", pady=(6, 10))
        self.notebook = ttk.Notebook(outer)
        self.notebook.pack(fill="both", expand=True)
        self.inputs = ttk.Frame(self.notebook, padding=12)
        self.results = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(self.inputs, text="1. Measurements and settings")
        self.notebook.add(self.results, text="2. Contributions and fit", state="disabled")

        files = ttk.LabelFrame(self.inputs, text="Measurements", padding=10)
        files.pack(fill="x")
        files.columnconfigure(2, weight=1)
        self.file_labels = {}
        for row, (key, caption) in enumerate((("a", "Pure compound A"), ("b", "Pure compound B"),
                                               ("mixture", "Mixture"), ("blank", "Blank"))):
            ttk.Label(files, text=caption, width=19).grid(row=row, column=0, sticky="w", pady=5)
            ttk.Button(files, text="Import...", command=lambda role=key: self.import_file(role)).grid(row=row, column=1, padx=8)
            label = ttk.Label(files, text="No measurement selected", wraplength=700)
            label.grid(row=row, column=2, sticky="w")
            self.file_labels[key] = label

        compounds = ttk.LabelFrame(self.inputs, text="Compound names and optional reference concentrations", padding=10)
        compounds.pack(fill="x", pady=10)
        self.name_a = tk.StringVar(value="4-OH-PLA")
        self.name_b = tk.StringVar(value="ILA")
        self.concentration_a = tk.StringVar()
        self.concentration_b = tk.StringVar()
        self.concentration_unit = tk.StringVar(value="µM")
        for row, (label, name, concentration) in enumerate((("A", self.name_a, self.concentration_a),
                                                           ("B", self.name_b, self.concentration_b))):
            ttk.Label(compounds, text=label).grid(row=row, column=0, sticky="w", pady=5)
            ttk.Entry(compounds, textvariable=name, width=23).grid(row=row, column=1, padx=8)
            ttk.Label(compounds, text="Pure reference concentration:").grid(row=row, column=2, padx=8)
            ttk.Entry(compounds, textvariable=concentration, width=12).grid(row=row, column=3)
        ttk.Combobox(compounds, textvariable=self.concentration_unit, values=("µM", "nM", "mM"),
                     state="readonly", width=7).grid(row=0, column=4, padx=8)
        ttk.Label(compounds, text="Leave concentrations blank for signal contributions only.\n"
                  "Concentration estimates assume linear, additive responses; signal % is not mole %.",
                  wraplength=900).grid(row=2, column=0, columnspan=5, sticky="w", pady=(8, 0))

        settings = ttk.LabelFrame(self.inputs, text="Analysis settings", padding=10)
        settings.pack(fill="x")
        self.background = tk.StringVar(value="Measured blank")
        self.lower = tk.StringVar()
        self.upper = tk.StringVar()
        self.conditions = tk.StringVar()
        ttk.Label(settings, text="Background:").grid(row=0, column=0, sticky="w")
        ttk.Combobox(settings, textvariable=self.background, values=tuple(self.BACKGROUNDS),
                     state="readonly", width=29).grid(row=0, column=1, sticky="w", padx=8)
        ttk.Label(settings, text="Potential range (V), optional:").grid(row=0, column=2, padx=8)
        ttk.Entry(settings, textvariable=self.lower, width=9).grid(row=0, column=3)
        ttk.Label(settings, text="to").grid(row=0, column=4, padx=5)
        ttk.Entry(settings, textvariable=self.upper, width=9).grid(row=0, column=5)
        ttk.Label(settings, text="Conditions / notes:").grid(row=1, column=0, sticky="w", pady=(10, 0))
        ttk.Entry(settings, textvariable=self.conditions, width=83).grid(row=1, column=1, columnspan=5, sticky="ew", padx=8, pady=(10, 0))

        table = ttk.LabelFrame(self.inputs, text="CSV / Excel import settings (apply when opening files)", padding=10)
        table.pack(fill="x", pady=10)
        self.x_column = tk.StringVar(value="1")
        self.y_column = tk.StringVar(value="2")
        self.x_unit = tk.StringVar(value="V")
        self.y_unit = tk.StringVar(value="µA")
        for col, (caption, variable) in enumerate((("Potential column", self.x_column), ("Current column", self.y_column))):
            ttk.Label(table, text=caption).grid(row=0, column=col * 2, padx=(0, 6))
            ttk.Entry(table, textvariable=variable, width=6).grid(row=0, column=col * 2 + 1, padx=(0, 18))
        ttk.Combobox(table, textvariable=self.x_unit, values=("V", "mV"), state="readonly", width=6).grid(row=0, column=4, padx=6)
        ttk.Combobox(table, textvariable=self.y_unit, values=("µA", "nA", "mA", "A"), state="readonly", width=6).grid(row=0, column=5, padx=6)
        ttk.Label(table, text="Columns start at 1. Recognized headers/session units override these unit defaults.\n"
                  "All imported curves are converted to V and µA. Session files offer a curve picker.",
                  wraplength=950).grid(row=1, column=0, columnspan=6, sticky="w", pady=(8, 0))

        actions = ttk.Frame(self.inputs)
        actions.pack(fill="x", pady=5)
        self.fit_button = ttk.Button(actions, text="Fit Mixture", command=self.run)
        self.fit_button.pack(side="left")
        ttk.Button(actions, text="Load synthetic example", command=self.load_demo).pack(side="left", padx=10)
        self.input_status = ttk.Label(self.inputs, text="Load both pure references and a mixture, then choose a background method.", wraplength=980)
        self.input_status.pack(anchor="w", pady=8)

        self.status = ttk.Label(self.results, wraplength=1020, font=("Segoe UI", 10, "bold"))
        self.results.columnconfigure(0, weight=1)
        self.results.rowconfigure(4, weight=1)
        self.status.grid(row=0, column=0, sticky="ew", pady=(0, 6))
        columns = ("compound", "current", "apex", "area", "scale", "concentration")
        self.summary = ttk.Treeview(self.results, columns=columns, show="headings", height=2)
        headers = ("Compound", "At fitted apex (µA)", "Apex % [95% interval]", "Area % [95% interval]",
                   "Reference scale", "Est. concentration [95% interval]")
        for key, title, width in zip(columns, headers, (130, 130, 170, 170, 100, 240)):
            self.summary.heading(key, text=title)
            self.summary.column(key, width=width, stretch=True)
        self.summary.grid(row=1, column=0, sticky="ew")
        horizontal = ttk.Scrollbar(self.results, orient="horizontal", command=self.summary.xview)
        horizontal.grid(row=2, column=0, sticky="ew")
        self.summary.configure(xscrollcommand=horizontal.set)
        self.notes = tk.Text(self.results, height=5, wrap="word", font=("Segoe UI", 9))
        self.notes.grid(row=3, column=0, sticky="ew", pady=6)
        self.notes.configure(state="disabled")
        self.plot_frame = ttk.Frame(self.results)
        self.plot_frame.grid(row=4, column=0, sticky="nsew")
        self.save_button = ttk.Button(self.results, text="Save workbook and plots...", state="disabled", command=self.save)
        self.save_button.grid(row=5, column=0, sticky="e", pady=(6, 0))
        for variable in (self.name_a, self.name_b, self.concentration_a, self.concentration_b,
                         self.concentration_unit, self.background, self.lower, self.upper, self.conditions,
                         self.x_column, self.y_column, self.x_unit, self.y_unit):
            variable.trace_add("write", self.invalidate)

    def invalidate(self, *_):
        self.result = None
        self.save_button.configure(state="disabled")
        self.notebook.select(self.inputs)
        self.notebook.tab(self.results, state="disabled")

    def _select_trace(self, traces):
        if len(traces) == 1:
            return traces[0]
        window = tk.Toplevel(self.master)
        window.title("Select one DPV curve")
        window.geometry("680x390")
        window.transient(self.master)
        listing = tk.Listbox(window, exportselection=False)
        listing.pack(fill="both", expand=True, padx=10, pady=10)
        for index, trace in enumerate(traces):
            listing.insert("end", f"{index + 1}. {trace.label} ({trace.potential.size} points)")
        listing.selection_set(0)
        chosen = []

        def accept():
            if listing.curselection():
                chosen.append(traces[listing.curselection()[0]])
                window.destroy()

        ttk.Button(window, text="Use selected curve", command=accept).pack(pady=(0, 10))
        window.grab_set()
        self.master.wait_window(window)
        return chosen[0] if chosen else None

    def import_file(self, role):
        path = filedialog.askopenfilename(parent=self.master, title="Import " + role,
                                         filetypes=[("Measurements", "*.pssession *.csv *.tsv *.txt *.xlsx *.xls"),
                                                    ("All files", "*.*")])
        if not path:
            return
        try:
            traces = load_traces(path, int(self.x_column.get()), int(self.y_column.get()), self.x_unit.get(), self.y_unit.get())
            trace = self._select_trace(traces)
            if trace is None:
                return
            self.set_trace(role, trace)
            self.input_status.configure(text=f"Loaded {trace.potential.size} points, converted to V and µA.")
        except Exception as error:
            messagebox.showerror("Could not import measurement", str(error), parent=self.master)

    def set_trace(self, role, trace):
        self.invalidate()
        self.traces[role] = trace
        self.file_labels[role].configure(text=Path(trace.source).name + " | " + trace.label)

    def load_demo(self):
        if self.demo_directory is None:
            self.demo_directory = tempfile.TemporaryDirectory(prefix="easi-mixture-demo-")
        paths = write_demo(self.demo_directory.name)
        for role, name in (("a", "reference_a_50uM"), ("b", "reference_b_50uM"),
                           ("mixture", "mixture_30uM_A_70uM_B"), ("blank", "blank")):
            self.set_trace(role, load_traces(paths[name])[0])
        self.name_a.set("Compound A")
        self.name_b.set("Compound B")
        self.concentration_a.set("50")
        self.concentration_b.set("50")
        self.concentration_unit.set("µM")
        self.background.set("Measured blank")
        self.lower.set("")
        self.upper.set("")
        self.conditions.set("SYNTHETIC DEMO: expected 30 µM A + 70 µM B; not experimental measurements")
        self.input_status.configure(text="Synthetic example loaded. Both pure references are 50 µM. Click Fit Mixture.")

    def run(self):
        self.invalidate()
        try:
            if not all(key in self.traces for key in ("a", "b", "mixture")):
                raise ValueError("Import both pure compounds and the mixture first.")
            concentrations = tuple(float(v.get().replace(",", ".")) if v.get().strip() else None
                                   for v in (self.concentration_a, self.concentration_b))
            bounds = None
            if self.lower.get().strip() or self.upper.get().strip():
                if not self.lower.get().strip() or not self.upper.get().strip():
                    raise ValueError("Enter both potential limits, or leave both blank.")
                bounds = (float(self.lower.get().replace(",", ".")), float(self.upper.get().replace(",", ".")))
            self.result = fit_mixture(
                self.traces["a"], self.traces["b"], self.traces["mixture"], self.traces.get("blank"),
                names=(self.name_a.get().strip(), self.name_b.get().strip()),
                reference_concentrations=concentrations, concentration_unit=self.concentration_unit.get(),
                background=self.BACKGROUNDS[self.background.get()], potential_range=bounds,
                conditions=self.conditions.get().strip(),
            )
            self.show_result()
        except Exception as error:
            self.result = None
            messagebox.showerror("Mixture analysis", str(error), parent=self.master)

    @staticmethod
    def _number(value):
        return f"{value:.4g}" if value is not None and np.isfinite(value) else "—"

    def _with_interval(self, row, value, low, high):
        answer = self._number(row[value])
        if row[low] is not None and row[high] is not None and np.isfinite([row[low], row[high]]).all():
            answer += f" [{self._number(row[low])}, {self._number(row[high])}]"
        return answer

    def show_result(self):
        result = self.result
        d = result.diagnostics
        self.status.configure(text=f"{d['Status']} | Relative curve error: {d['Relative curve error']:.1%} | "
                              f"Reference condition number: {d['Normalized condition number']:.2g} | "
                              f"Fit range: {d['Fit start (V)']:.4g}–{d['Fit end (V)']:.4g} V",
                              foreground="#267046" if d["Status"] == "Model checks passed" else "#9b410d")
        for child in self.summary.get_children():
            self.summary.delete(child)
        for _, row in result.components.iterrows():
            concentration = self._with_interval(row, "Estimated concentration (linear response assumed)",
                                               "Concentration 95% low", "Concentration 95% high")
            if concentration != "—":
                concentration += " " + row["Concentration unit"]
            self.summary.insert("", "end", values=(
                row["Compound"], self._number(row["Current at combined fitted apex (µA)"]),
                self._with_interval(row, "Apex signal (%)", "Apex signal 95% low (%)", "Apex signal 95% high (%)"),
                self._with_interval(row, "Integrated signal (%)", "Integrated signal 95% low (%)", "Integrated signal 95% high (%)"),
                self._number(row["Scale"]), concentration))
        self.notes.configure(state="normal")
        self.notes.delete("1.0", "end")
        self.notes.insert("end", "\n".join(result.notes))
        self.notes.configure(state="disabled")
        for child in self.plot_frame.winfo_children():
            child.destroy()
        if self.figure is not None:
            self.figure.clear()
        self.figure = plot_mixture(result)
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.plot_frame)
        self.canvas.draw()
        toolbar = NavigationToolbar2Tk(self.canvas, self.plot_frame, pack_toolbar=False)
        toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.notebook.tab(self.results, state="normal")
        self.notebook.select(self.results)
        self.save_button.configure(state="normal")

    def save(self):
        if self.result is None:
            return
        path = filedialog.asksaveasfilename(parent=self.master, title="Save mixture analysis",
                                          defaultextension=".xlsx", filetypes=[("Excel workbook", "*.xlsx")])
        if not path:
            return
        try:
            paths = save_mixture(self.result, path)
            messagebox.showinfo("Mixture analysis saved", "Saved:\n" + "\n".join(map(str, paths)), parent=self.master)
        except Exception as error:
            messagebox.showerror("Could not save results", str(error), parent=self.master)

    def close(self):
        if self.figure is not None:
            self.figure.clear()
        if self.demo_directory is not None:
            self.demo_directory.cleanup()
        self.master.destroy()
