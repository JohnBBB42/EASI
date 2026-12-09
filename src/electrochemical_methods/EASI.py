"""
Created on Fri Aug 21 14:11:08 2024
@author: jonatanemilsvendsen
"""
#_____________________________
# Presetting
#_____________________________

# Tweaks and ideas
# Have to import files after choosing interval - chose range after import # THIS I THINK WILL SOLVE MANE ISSUES
# Results for specific graphs - DPV Analysis, LOD and T-test

# Methods - Check
# Baseline correction methods: Gaussian, polynomial, linear, Savitzky-Golay
# Peak fitting Gaussian fit or rarely Lorentzian fit
# Calibration curve - Linear curve!
# LOQ
# Levenberg Marquardt and gaussian fitting for iteration

# Important
# Peak deconvolution - working on it - DONE (maybe not)
# Baseline correction should be for each analyte - DONE?
# Take multiple pstrace files

# Easy to do
# Report Peak height and center of gravity (peak location) - DONE
# Say how many peaks are in the data
# peak maxima, position, FWHM, Relative standard deviation (RSD)
# Peak placement vs concentration plot 
# In analyze peak current show ax+b formula

# Reporting
# Make a data sheet with all the results - Done
# Look at which Statistics to include
# Report of the fit analysis
# Look at Neetis notebook - Done
# Excel file output with all the results

# User friendliness


import os, sys, re
abspath = os.path.abspath(__file__)
dname = os.path.dirname(abspath)
os.chdir(dname)
sys.path.append(dname)

# Import packages
import csv
import json
import pandas as pd
import tempfile
import numpy as np
import tkinter as tk
from collections import defaultdict
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.stats import linregress
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter, find_peaks, peak_widths
from datetime import datetime
from tkinter import ttk
import pandas as pd
from tkinter import Button, END, Entry, Label, LabelFrame, OptionMenu, StringVar, messagebox, Toplevel, filedialog, simpledialog
import hashlib
from PIL import Image
from matplotlib import pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from electrochemical_methods.Analysis_CV import Analysis_CV
from electrochemical_methods.Analysis_DPV import Analysis_DPV
from electrochemical_methods.Analysis_EIS import Analysis_EIS
from electrochemical_methods.Mixture_Analysis_App import MixtureAnalysisApp
from electrochemical_methods.Plotting import Plots_all_imported
# from electrochemical_methods.EASI_Plotting import (
#     plot_data_array,
#     plot_data_array_with_corrected_baseline,
#     plot_concentrations_vs_mean_peak_currents,
#     analyze_peak_currents,
#     plot_observed_vs_expected_concentration,
# )
# from electrochemical_methods.EASI_Utils import (
#     open_plot_selection_window,
#     toggle_all,
# )


class CVApp:
    def __init__(self, master):
        self.master = master
        master.title("CV Analysis")
        master.geometry("500x330")  # slightly taller for Save button

        self.df = None
        self.filepath = None

        self._is_pssession = False
        self.cv_results = None      # <-- store last results (like EIS)
        self._cv_args = None        # <-- store last analysis args for re-run fallback

        self.options = ["CV Analysis"]
        self.clicked = StringVar(value=self.options[0])

        frame = LabelFrame(master, text="Select Analysis")
        frame.pack(padx=10, pady=10, fill="x")
        OptionMenu(frame, self.clicked, *self.options).pack(fill="x")

        Button(master, text="Import File", command=self.import_file).pack(pady=5)
        self.file_label = Label(master, text="No file selected")
        self.file_label.pack(pady=5)

        Button(master, text="Run Analysis", command=self.run_analysis).pack(pady=5)

        # NEW: Save results button (like EIS)
        self.save_button = Button(master, text="Save Results", command=self.save_results, state=tk.DISABLED)
        self.save_button.pack(pady=5)


    def load_pssession_cv(self, path: str):
        """
        Returns:
            dfs    : list[pd.DataFrame]  each df has columns: Potential, Current
            titles : list[str]           one title per curve (measurement title + curve index)
        """
        import json
        import numpy as np
        import pandas as pd

        def get_ci(d, key, default=None):
            """case-insensitive dict get"""
            if not isinstance(d, dict):
                return default
            if key in d:
                return d[key]
            lk = key.lower()
            for k in d.keys():
                if str(k).lower() == lk:
                    return d[k]
            return default

        def to_float_array(obj):
            """
            Handles PalmSens styles:
            - [1,2,3]
            - [{"v":1.0},{"v":2.0},...]
            - [{"V":1.0},{"V":2.0},...]
            - {"DataValues":[{"v":...}, ...]}
            """
            if obj is None:
                return None

            # unwrap AxisDataArray-like dicts
            if isinstance(obj, dict):
                dv = get_ci(obj, "DataValues") or get_ci(obj, "datavalues")
                if dv is not None:
                    obj = dv

            if isinstance(obj, list):
                if len(obj) == 0:
                    return np.array([], dtype=float)

                # list of dicts
                if isinstance(obj[0], dict):
                    out = []
                    for dct in obj:
                        if not isinstance(dct, dict):
                            return None
                        if "v" in dct:
                            out.append(float(dct["v"]))
                        elif "V" in dct:
                            out.append(float(dct["V"]))
                        else:
                            # fallback: first numeric value in dict
                            found = False
                            for vv in dct.values():
                                try:
                                    out.append(float(vv))
                                    found = True
                                    break
                                except Exception:
                                    pass
                            if not found:
                                return None
                    return np.array(out, dtype=float)

                # list of numerics
                try:
                    return np.array(obj, dtype=float)
                except Exception:
                    return None

            # scalar / unknown
            try:
                return np.array(obj, dtype=float)
            except Exception:
                return None

        def extract_from_values(container, want: str):
            """
            Some session formats store signals like:
            container["Values"] = [{"Description":"Potential","DataValues":[{"v":...},...]}, ...]
            want: "potential" or "current"
            """
            if not isinstance(container, dict):
                return None

            values = get_ci(container, "Values") or get_ci(container, "values") or []
            if not isinstance(values, list):
                return None

            if want == "potential":
                needles = ["potential", "voltage"]
            else:
                needles = ["current"]

            for v in values:
                desc = (get_ci(v, "Description") or get_ci(v, "description") or "")
                desc_l = str(desc).lower()
                if any(n in desc_l for n in needles):
                    arr = get_ci(v, "DataValues") or get_ci(v, "datavalues")
                    arr = to_float_array(arr)
                    if arr is not None and len(arr) > 0:
                        return arr
            return None

        # --- read UTF-16 and extract JSON blob ---
        with open(path, "r", encoding="utf-16") as fh:
            txt = fh.read()

        l = txt.find("{")
        if l < 0:
            raise ValueError("Cannot locate JSON start in session file")

        depth, r = 0, None
        for i, ch in enumerate(txt[l:], l):
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
            if depth == 0:
                r = i
                break
        if r is None:
            raise ValueError("Cannot locate JSON end in session file")

        sess = json.loads(txt[l:r + 1])
        measurements = get_ci(sess, "Measurements") or get_ci(sess, "measurements") or []

        dfs, titles = [], []

        for meas in measurements:
            title = get_ci(meas, "Title") or get_ci(meas, "title") or "CV"

            curves = (
                get_ci(meas, "Curves")
                or get_ci(meas, "curves")
                or get_ci(meas, "CurveList")
                or get_ci(meas, "curvelist")
                or []
            )
            if not isinstance(curves, list):
                curves = []

            for j, curve in enumerate(curves, start=1):
                X = Y = None

                # ---- 1) RawDataArray: X/Y or Potential/Current ----
                raw = get_ci(curve, "RawDataArray") or get_ci(curve, "rawdataarray")
                if isinstance(raw, dict):
                    X = (
                        get_ci(raw, "X") or get_ci(raw, "x")
                        or get_ci(raw, "Potential") or get_ci(raw, "potential")
                        or get_ci(raw, "E") or get_ci(raw, "e")
                    )
                    Y = (
                        get_ci(raw, "Y") or get_ci(raw, "y")
                        or get_ci(raw, "Current") or get_ci(raw, "current")
                        or get_ci(raw, "I") or get_ci(raw, "i")
                    )
                    X = to_float_array(X)
                    Y = to_float_array(Y)

                # ---- 2) AxisDataArray: XAxisDataArray / YAxisDataArray ----
                if X is None or Y is None or len(X) == 0 or len(X) != len(Y):
                    X = to_float_array(get_ci(curve, "XAxisDataArray") or get_ci(curve, "xaxisdataarray"))
                    Y = to_float_array(get_ci(curve, "YAxisDataArray") or get_ci(curve, "yaxisdataarray"))

                # ---- 3) Values list with Descriptions (try curve, then measurement) ----
                if X is None or Y is None or len(X) == 0 or len(X) != len(Y):
                    X = extract_from_values(curve, "potential")
                    if X is None:
                        X = extract_from_values(meas, "potential")
                    Y = extract_from_values(curve, "current")
                    if Y is None:
                        Y = extract_from_values(meas, "current")

                # validate
                if X is None or Y is None:
                    continue
                if len(X) == 0 or len(Y) == 0 or len(X) != len(Y):
                    continue

                df = pd.DataFrame({"Potential": X, "Current": Y})
                dfs.append(df)
                titles.append(f"{title} | curve {j}")

        if not dfs:
            example_keys = []
            if measurements and isinstance(measurements[0], dict):
                example_keys = list(measurements[0].keys())[:25]
            raise ValueError(
                "No CV curves found in session. Tried RawDataArray.(X/Y, Potential/Current), "
                "XAxisDataArray/YAxisDataArray, and Values[*].{Description,DataValues}. "
                f"First measurement keys: {example_keys}"
            )

        return dfs, titles


    def import_file(self):
        import os
        import pandas as pd
        from tkinter import messagebox, filedialog, Toplevel, Listbox, Button

        self.filepath = filedialog.askopenfilename(
            filetypes=[
                ("PalmSens session", "*.pssession"),
                ("CSV files", "*.csv"),
                ("Excel files", "*.xlsx;*.xls"),
                ("All files", "*.*"),
            ]
        )
        if not self.filepath:
            return

        self.file_label.config(text=self.filepath)
        ext = os.path.splitext(self.filepath)[1].lower()

        try:
            if ext == ".pssession":
                dfs, titles = self.load_pssession_cv(self.filepath)
                self._is_pssession = True

                # If only one curve, just use it
                if len(dfs) == 1:
                    self.df = dfs[0]
                    self.file_label.config(text=f"{self.filepath}  |  {titles[0]}")
                    return

                # Otherwise: picker window
                chosen = {"i": 0}
                win = Toplevel(self.master)
                win.title("Select CV curve in session")

                lb = Listbox(win, width=80, height=min(20, len(titles)))
                for i, t in enumerate(titles):
                    lb.insert("end", f"{i+1}: {t}")
                lb.selection_set(0)
                lb.pack(padx=10, pady=10, fill="both", expand=True)

                def on_ok():
                    sel = lb.curselection()
                    if sel:
                        chosen["i"] = int(sel[0])
                    win.destroy()

                Button(win, text="Use selected", command=on_ok).pack(pady=10)
                win.grab_set()
                win.wait_window()

                self.df = dfs[chosen["i"]]
                self.file_label.config(text=f"{self.filepath}  |  {titles[chosen['i']]}")

            elif ext == ".csv":
                self._is_pssession = False
                self.df = pd.read_csv(self.filepath, header=None)

            else:
                self._is_pssession = False
                self.df = pd.read_excel(self.filepath, header=None)

        except Exception as e:
            messagebox.showerror("File Error", f"Could not read file: {e}")
            self.df = None

    def run_analysis(self):
        from tkinter import messagebox

        if self.df is None or self.df.empty:
            messagebox.showwarning("No Data", "Please import a valid file first.")
            return

        # Decide parsing settings
        if getattr(self, "_is_pssession", False):
            values_row_start = 1
            pot_col = 1
            cur_col = 2
            scan_col = 0
            scan_number = 1
        else:
            num_cols = self.df.shape[1]
            if num_cols < 2:
                messagebox.showerror("Column Error", "Data must have at least 2 columns.")
                return

            pot_col = 1
            cur_col = 2
            scan_col = 3 if num_cols >= 3 else 0
            scan_number = 1
            values_row_start = 2  # keep your existing behavior

        # store args so save_results can rerun if needed
        self._cv_args = dict(
            values_row_start=values_row_start,
            potential_column=pot_col,
            current_column=cur_col,
            scan_column=scan_col,
            scan_number=scan_number,
            potential_unit="V",
            current_unit="A",
            num_decimals=3,
        )

        try:
            # IMPORTANT: do NOT save here. Only show plot and keep fig.
            self.cv_results = Analysis_CV(
                df=self.df,
                saving_folder=None,      # <-- don't ask user yet
                show_plot=True,
                return_fig=True,
                **self._cv_args
            )

            self.save_button.config(state=tk.NORMAL)

            messagebox.showinfo(
                "Success",
                "CV analysis done (plot shown).\n"
                "You can now click 'Save Results'.\n\n"
                f"E_pa={self.cv_results['E_pa']:.4g} V, i_pa={self.cv_results['i_pa']:.4g} A\n"
                f"E_pc={self.cv_results['E_pc']:.4g} V, i_pc={self.cv_results['i_pc']:.4g} A"
            )

        except Exception as e:
            messagebox.showerror("Analysis Error", f"CV analysis failed:\n{e}")
            self.cv_results = None
            self.save_button.config(state=tk.DISABLED)


    def save_results(self):
        import os
        import csv
        from tkinter import messagebox, filedialog, simpledialog

        if not self.cv_results:
            messagebox.showwarning("No Results", "Run the analysis first.")
            return

        save_dir = filedialog.askdirectory(title="Select folder to save CV results")
        if not save_dir:
            return

        base_name = simpledialog.askstring("File name", "Enter a base file name (no extension):")
        if not base_name:
            return

        pdf_path = os.path.join(save_dir, f"{base_name}_CV_plot.pdf")
        csv_path = os.path.join(save_dir, f"{base_name}_CV_results.csv")

        # 1) Save plot (use fig if we have it; otherwise rerun silently to regenerate fig)
        fig = self.cv_results.get("fig", None)
        if fig is None:
            if not self._cv_args:
                messagebox.showerror("Save Error", "Missing analysis parameters to regenerate plot.")
                return
            tmp = Analysis_CV(
                df=self.df,
                saving_folder=None,
                show_plot=False,
                return_fig=True,
                **self._cv_args
            )
            fig = tmp.get("fig", None)

        if fig is None:
            messagebox.showerror("Save Error", "Could not obtain a figure to save.")
            return

        fig.savefig(pdf_path, bbox_inches="tight")

        # 2) Save numeric results (csv)
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["Metric", "Value"])
            w.writerow(["E_pa", self.cv_results.get("E_pa")])
            w.writerow(["i_pa (baseline-corrected)", self.cv_results.get("i_pa")])
            w.writerow(["E_pc", self.cv_results.get("E_pc")])
            w.writerow(["i_pc (baseline-corrected)", self.cv_results.get("i_pc")])
            w.writerow(["Delta_E", self.cv_results.get("E_diff")])

        messagebox.showinfo("Saved", f"Saved:\n{pdf_path}\n{csv_path}")



class EISApp:
    def __init__(self, master):
        self.master = master
        master.title("EIS Analysis")
        master.geometry("500x330")  # a bit taller for Save button

        self.df = None
        self.filepath = None

        self.eis_results = None     # <-- NEW: store last analysis results
        self.save_directory = None  # optional

        self.options = ["EIS Analysis"]
        self.clicked = StringVar(value=self.options[0])

        frame = LabelFrame(master, text="Select Analysis")
        frame.pack(padx=10, pady=10, fill="x")
        OptionMenu(frame, self.clicked, *self.options).pack(fill="x")

        Button(master, text="Import File", command=self.import_file).pack(pady=5)
        self.file_label = Label(master, text="No file selected")
        self.file_label.pack(pady=5)

        Button(master, text="Run Analysis", command=self.run_analysis).pack(pady=5)

        # NEW: Save results button (like DPV)
        self.save_button = Button(master, text="Save Results", command=self.save_results, state=tk.DISABLED)
        self.save_button.pack(pady=5)


    def load_pssession_eis(self, path: str):
        """
        Returns:
            dfs    : list[pd.DataFrame]  each df has columns: Index, Frequency, ZRe, ZIm
            titles : list[str]           one title per dataset (measurement title)
        """
        import json
        import numpy as np
        import pandas as pd

        def get_ci(d, key, default=None):
            if not isinstance(d, dict):
                return default
            if key in d:
                return d[key]
            lk = key.lower()
            for k in d.keys():
                if str(k).lower() == lk:
                    return d[k]
            return default

        # --- read UTF-16 and extract JSON blob ---
        with open(path, "r", encoding="utf-16") as fh:
            txt = fh.read()

        l = txt.find("{")
        if l < 0:
            raise ValueError("Cannot locate JSON start in session file")

        depth, r = 0, None
        for i, ch in enumerate(txt[l:], l):
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
            if depth == 0:
                r = i
                break
        if r is None:
            raise ValueError("Cannot locate JSON end in session file")

        sess = json.loads(txt[l:r + 1])

        measurements = get_ci(sess, "Measurements") or get_ci(sess, "measurements") or []

        def extract_array(values_list, desc: str):
            target = desc.lower()
            for v in values_list:
                d = (get_ci(v, "Description", "") or get_ci(v, "description", "")).lower()
                if d != target:
                    continue

                arr = get_ci(v, "DataValues") or get_ci(v, "datavalues")
                if arr is None:
                    return None

                # PalmSens often stores list of dicts: [{"v": 123.4}, ...]
                if isinstance(arr, list) and arr and isinstance(arr[0], dict):
                    out = []
                    for dct in arr:
                        if "v" in dct:
                            out.append(float(dct["v"]))
                        elif "V" in dct:
                            out.append(float(dct["V"]))
                        else:
                            # fallback: first numeric value in dict
                            found = False
                            for vv in dct.values():
                                try:
                                    out.append(float(vv))
                                    found = True
                                    break
                                except Exception:
                                    pass
                            if not found:
                                return None
                    return np.array(out, dtype=float)

                return np.array(arr, dtype=float)

            return None

        dfs, titles = [], []

        for meas in measurements:
            eis_list = get_ci(meas, "EISDataList") or get_ci(meas, "eisdatalist")
            if not eis_list:
                continue

            title = get_ci(meas, "Title") or get_ci(meas, "title") or "EIS"

            for eis in eis_list:
                ds = get_ci(eis, "Dataset") or get_ci(eis, "dataset")
                if not ds:
                    continue

                values = get_ci(ds, "Values") or get_ci(ds, "values")
                if not values:
                    continue

                # IMPORTANT: do NOT use `or` with numpy arrays
                freq = extract_array(values, "Frequency")
                if freq is None:
                    freq = extract_array(values, "Freq")

                zre = extract_array(values, "ZRe")
                if zre is None:
                    zre = extract_array(values, "Zreal")

                zim = extract_array(values, "ZIm")
                if zim is None:
                    zim = extract_array(values, "Zimag")

                if freq is None or zre is None or zim is None:
                    continue
                if not (len(freq) == len(zre) == len(zim)):
                    continue

                # optional: flip if imag is negative (depends on export)
                # if np.nanmedian(zim) < 0:
                #     zim = -zim

                df = pd.DataFrame({
                    "Index": np.arange(len(freq), dtype=int),
                    "Frequency": freq,
                    "ZRe": zre,
                    "ZIm": zim,
                })

                dfs.append(df)
                titles.append(title)

        if not dfs:
            raise ValueError(
                "No EIS datasets found in session. "
                "Expected measurements[*].eisdatalist[*].dataset.values with Frequency/ZRe/ZIm."
            )

        return dfs, titles


    def import_file(self):
        import os
        import pandas as pd
        from tkinter import messagebox, filedialog, Toplevel, Listbox, Button

        self.filepath = filedialog.askopenfilename(
            filetypes=[
                ("PalmSens session", "*.pssession"),
                ("CSV files", "*.csv"),
                ("Excel files", "*.xlsx;*.xls"),
                ("All files", "*.*"),
            ]
        )
        if not self.filepath:
            return

        self.file_label.config(text=self.filepath)

        ext = os.path.splitext(self.filepath)[1].lower()

        try:
            if ext == ".pssession":
                dfs, titles = self.load_pssession_eis(self.filepath)

                # If only one dataset, just use it
                if len(dfs) == 1:
                    self.df = dfs[0]
                    self.file_label.config(text=f"{self.filepath}  |  {titles[0]}")
                    return

                # Otherwise: simple picker window
                chosen = {"i": 0}

                win = Toplevel(self.master)
                win.title("Select EIS dataset in session")

                lb = Listbox(win, width=80, height=min(20, len(titles)))
                for i, t in enumerate(titles):
                    lb.insert("end", f"{i+1}: {t}")
                lb.selection_set(0)
                lb.pack(padx=10, pady=10, fill="both", expand=True)

                def on_ok():
                    sel = lb.curselection()
                    if sel:
                        chosen["i"] = int(sel[0])
                    win.destroy()

                Button(win, text="Use selected", command=on_ok).pack(pady=10)
                win.grab_set()
                win.wait_window()

                self.df = dfs[chosen["i"]]
                self.file_label.config(text=f"{self.filepath}  |  {titles[chosen['i']]}")

            elif ext == ".csv":
                self.df = pd.read_csv(self.filepath, header=0)

            else:
                self.df = pd.read_excel(self.filepath, header=0)

        except Exception as e:
            messagebox.showerror("File Error", f"Could not read file: {e}")
            self.df = None


    def run_analysis(self):
        from tkinter import messagebox

        if self.df is None or self.df.empty:
            messagebox.showwarning("No Data", "Please import a valid file first.")
            return

        selected_option = self.clicked.get()
        if selected_option != "EIS Analysis":
            return

        try:
            # For your current files: Z' is col 3, -Z'' is col 4 (1-based)
            # Keep your current settings
            self.eis_results = Analysis_EIS(
                df=self.df,
                values_row_start=1,
                real_col=3,
                imag_col=4,
                x_start=None, x_end=None,
                y_start=None, y_end=None,
                unit="Ω",
                circle_pt1_index=0,
                circle_pt2_index=0,
                saving_folder=None,      # <-- IMPORTANT: don't ask user now
                show_plot=True,          # <-- show the plot now
                return_fig=True          # <-- keep fig so we can save later
            )

            self.save_button.config(state=tk.NORMAL)
            messagebox.showinfo("Success", "EIS analysis done (plot shown). You can now click 'Save Results'.")

        except Exception as e:
            messagebox.showerror("Error", str(e))
            self.eis_results = None
            self.save_button.config(state=tk.DISABLED)

    def save_results(self):
        import os
        import csv
        from tkinter import messagebox, filedialog, simpledialog

        if not self.eis_results:
            messagebox.showwarning("No Results", "Run the analysis first.")
            return

        save_dir = filedialog.askdirectory(title="Select folder to save EIS results")
        if not save_dir:
            return

        base_name = simpledialog.askstring("File name", "Enter a base file name (no extension):")
        if not base_name:
            return

        # 1) Save plot
        pdf_path = os.path.join(save_dir, f"{base_name}_EIS_plot.pdf")

        fig = self.eis_results.get("fig", None)
        if fig is not None:
            fig.savefig(pdf_path, bbox_inches="tight")
        else:
            # fallback: re-run analysis silently to regenerate a fig
            tmp = Analysis_EIS(
                df=self.df,
                values_row_start=1,
                real_col=3,
                imag_col=4,
                unit=self.eis_results.get("unit", "Ω"),
                circle_pt1_index=0,
                circle_pt2_index=0,
                saving_folder=None,
                show_plot=False,
                return_fig=True
            )
            tmp["fig"].savefig(pdf_path, bbox_inches="tight")

        # 2) Save numeric results (csv)
        csv_path = os.path.join(save_dir, f"{base_name}_EIS_results.csv")

        circle = self.eis_results.get("circle") or {}
        linear = self.eis_results.get("linear") or {}

        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["Metric", "Value"])
            w.writerow(["Diameter (D)", self.eis_results.get("diameter")])
            w.writerow(["Unit", self.eis_results.get("unit")])

            w.writerow([])
            w.writerow(["Semicircle fit", ""])
            w.writerow(["x_start (left intercept)", circle.get("x_start")])
            w.writerow(["x_end (right intercept)", circle.get("x_end")])
            w.writerow(["X_c", circle.get("X_c")])
            w.writerow(["R", circle.get("R")])
            w.writerow(["D", circle.get("D")])

            w.writerow([])
            w.writerow(["Linear tail fit", ""])
            w.writerow(["Slope", linear.get("slope")])
            w.writerow(["Intercept", linear.get("intercept")])
            w.writerow(["R2", linear.get("r2")])

        messagebox.showinfo(
            "Saved",
            f"Saved:\n{pdf_path}\n{csv_path}"
        )



class Custom_Plot_App:
    def __init__(self,master):
        self.master = master
        master.title('Customized Plotting')
        master.geometry("500x400")
        
        # Drop down boxes
        self.options = ["Plot imported files"]
        self.clicked = StringVar()
        self.clicked.set(self.options[0])
        
        # Make frame
        self.frame = LabelFrame(master,text="Select analysis", height=5, width=5)
        self.frame.grid(row=0,column=1)
        #_____________________________
        # Dropdown menu
        #_____________________________
        dropAnalys = OptionMenu(self.frame, self.clicked, *self.options)
        dropAnalys.grid(row=0, column=1)
        
        self.clicked.trace("w",self.change) #track if something happens to variable
        
        #_____________________________
        # Initial Entry boxes
        #_____________________________
        self.variable1 = self.entry_box('values_row_start',2,1,2)
        self.variable2 = self.entry_box('x_column',3,1,2)
        self.variable3 = self.entry_box('y_column',4,1,5)
        self.variable4 = self.entry_box('x_start',5,1,"")
        self.variable5 = self.entry_box('x_end',6,1,"")
        self.variable6 = self.entry_box('y_start',7,1,"")
        self.variable7 = self.entry_box('y_end',8,1,"")
        self.variable8 = self.entry_box('x_label',9,1,"")
        self.variable9 = self.entry_box('y_label',10,1,"")
        self.variable10 = self.entry_box('plot_title',11,1,"")
        
        #_____________________________
        # Info boxes
        #_____________________________
        self.button1 = Button(master, text = "info",command=self.info_box1).grid(row=2, column=2)
        self.button2 = Button(master, text = "info", command=self.info_box2).grid(row=3, column=2)
        self.button3 = Button(master, text = "info", command=self.info_box3).grid(row=4, column=2)
        self.button4 = Button(master, text = "info", command=self.info_box4).grid(row=5, column=2)
        self.button5 = Button(master, text = "info", command=self.info_box5).grid(row=6, column=2)
        self.button6 = Button(master, text = "info", command=self.info_box6).grid(row=7, column=2)
        self.button7 = Button(master, text = "info", command=self.info_box7).grid(row=8, column=2)
        self.button8 = Button(master, text = "info", command=self.info_box8).grid(row=9, column=2)
        self.button9 = Button(master, text = "info", command=self.info_box9).grid(row=10, column=2)
        self.button10 = Button(master, text = "info", command=self.info_box10).grid(row=11, column=2)

                
        #_____________________________
        # Run button
        #_____________________________
        self.run_button = Button(master,text="Run!",command = self.onclick)
        self.run_button.grid(row=12,column=1)
        
    #_____________________________
    # Info boxes - Text definitions
    #_____________________________ 
    def info_box1(self):
        Text = "The row for which the First value appears in the excel/csv file."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box2(self):
        if self.clicked.get() == self.options[0]:
            Text = "CCheck your excel/csv file and list the column number of where the x-values appear."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box3(self):
        if self.clicked.get() == self.options[0]:
            Text = "Check your excel/csv file and list the column number of where the y-values appear."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box4(self):
        if self.clicked.get() == self.options[0]:
            Text = "Insert value for Start interval of x-values. NB: both x_start and x_end must be inserted for the interval range to be created."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box5(self):
        if self.clicked.get() == self.options[0]:
            Text = "Insert value for End interval of x-values. NB: both x_start and x_end must be inserted for the interval range to be created."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box6(self):
        if self.clicked.get() == self.options[0]:
            Text = "Insert value for Start interval of y-values. NB: both y_start and y_end must be inserted for the interval range to be created."
        tk.messagebox.showinfo("Info",str(Text))
    
    def info_box7(self):
        if self.clicked.get() == self.options[0]:
            Text = "Insert value for End interval of y-values. NB: both y_start and y_end must be inserted for the interval range to be created."
        tk.messagebox.showinfo("Info",str(Text))        

    def info_box8(self):
        if self.clicked.get() == self.options[0]:
            Text = "Type the x-label."
        tk.messagebox.showinfo("Info",str(Text))  
    
    def info_box9(self):
        if self.clicked.get() == self.options[0]:
            Text = "Type the y-label."
        tk.messagebox.showinfo("Info",str(Text))  
    
    def info_box10(self):
        if self.clicked.get() == self.options[0]:
            Text = "Type the plot-title."
        tk.messagebox.showinfo("Info",str(Text))  
    #_____________________________
    # Entry boxes
    #_____________________________
    def entry_box(self,Text, row, column, default_input, width = 20):
        Text = str(Text)
        Label(self.master, text=str(Text),width = width).grid(row=row)
        E = Entry(self.master)
        E.insert(END,str(default_input))
        E.grid(row=row, column=column) 
        return E

    def change(self, *args):
        if self.clicked.get() == self.options[0]:
            self.variable1 = self.entry_box('values_row_start',2,1,2)
            self.variable2 = self.entry_box('x_column',3,1,2)
            self.variable3 = self.entry_box('y_column',4,1,5)
            self.variable4 = self.entry_box('x_start',5,1,"")
            self.variable5 = self.entry_box('x_end',6,1,"")
            self.variable6 = self.entry_box('y_start',7,1,"")
            self.variable7 = self.entry_box('y_end',8,1,"")
            self.variable8 = self.entry_box('x_label',9,1,"")
            self.variable9 = self.entry_box('y_label',10,1,"")
            self.variable10 = self.entry_box('plot_title',11,1,"")
        else:
            pass

    #_____________________________
    # Save input in entry boxes and function for run-command
    #_____________________________
    
    def onclick(self,*args): 
        self.variable1_get = self.variable1.get()
        self.variable2_get = self.variable2.get()
        self.variable3_get = self.variable3.get()
        self.variable4_get = self.variable4.get()
        self.variable5_get = self.variable5.get()
        self.variable6_get = self.variable6.get()
        self.variable7_get = self.variable7.get()
        self.variable8_get = self.variable8.get()
        self.variable9_get = self.variable9.get()
        self.variable10_get = self.variable10.get()
        values = [int(self.variable1_get),int(self.variable2_get),int(self.variable3_get),str(self.variable4_get),str(self.variable5_get),
                  str(self.variable6_get),str(self.variable7_get),str(self.variable8_get),str(self.variable9_get),str(self.variable10_get)]
        
        #option to close tkinter window
        #self.close_window

        if self.clicked.get() == self.options[0]:
            Plots_all_imported(values[0], values[1],values[2],values[3],values[4],values[5],values[6],values[7],values[8],values[9])
        else:
            pass
        
    def close_window(self): 
        self.master.destroy()

class DPVApp:
    def __init__(self, master, main_window):
        self.master = master
        self.main_window = main_window
        master.title('DPV analysis')
        # Positioning the DPV window next to the main window
        master.geometry("420x640+{}+{}".format(main_window.winfo_x() + main_window.winfo_width(), main_window.winfo_y()))

        # Create a main frame to center everything
        self.main_frame = tk.Frame(master)
        self.main_frame.pack(expand=True, fill='both')

        # Variable to store the directory path for saving results
        self.save_directory = None
        self.last_analysis_option = None  # which analysis actually produced the current results
        self.analysis_results = None  # Store analysis results
        self.deconv_results = None        # populated by Peak Deconvolution
        self.filepath = None
        self.blank_filepath = None

        # Drop down boxes
        self.options = [
            "DPV analysis", 
            #"Plot Data Array", 
            "Plot Data Array with Corrected Baseline", 
            #"Plot Concentrations vs Mean Peak Currents", 
            "Analyze Peak Currents",
            "Observed vs Expected Concentration",
            "LOD Analysis",
            "T-test Analysis",
            "Generate Peak Report",    # ← NEW
            "Peak Deconvolution",
            "Residual vs Potential Plot",
        ]
        self.clicked = StringVar()
        self.clicked.set(self.options[0])

        # Make frame
        self.frame = LabelFrame(self.main_frame, text="Select analysis", height=5, width=5)
        self.frame.pack(padx=10, pady=10, fill="x")

        # Dropdown menu
        dropAnalys = OptionMenu(self.frame, self.clicked, *self.options)
        dropAnalys.pack(padx=10, pady=10, fill="x")

        self.clicked.trace("w", self.change)  # track if something happens to variable
        
        # ------------------------
        # Add Metadata Fields Entry:
        # ------------------------
        self.metadata_fields_label = Label(self.main_frame, text="Metadata Fields (comma separated):")
        self.metadata_fields_label.pack(padx=10, pady=5)
        self.metadata_fields_entry = Entry(self.main_frame, width=50)
        # Set a default string that represents the default field names
        self.metadata_fields_entry.insert(END, "Electrode,Analytes,Concentration,Method")
        self.metadata_fields_entry.pack(padx=10, pady=5)

        # -------------------------------------------------
        # Peak-region selector (one line, free-text)
        # -------------------------------------------------
        self.peak_label = tk.Label(self.main_frame,
                                text="Peak regions e.g.  HX:0.78-0.88; UA:0.32-0.40,0.82-0.92")
        self.peak_label.pack(padx=10, pady=(15, 5))

        self.peak_entry = tk.Entry(self.main_frame, width=45)
        self.peak_entry.pack(padx=10, pady=5)

        # keep a parsed copy here
        self.peak_regions = None

        #-------------------------
        # Import file(s)
        #-------------------------

        # Import file button
        self.import_button = Button(self.main_frame, text="Import File", command=self.import_file)
        self.import_button.pack(pady=10)

        # Display file path
        self.file_path_label = Label(self.main_frame, text="No file selected", wraplength=300)
        self.file_path_label.pack(pady=10)

        # Import blank responses file button
        self.import_blank_button = Button(self.main_frame, text="Import Blank Responses File (Optional)", command=self.import_blank_file)
        self.import_blank_button.pack(pady=10)

        # Display blank responses file path
        self.blank_file_path_label = Label(self.main_frame, text="No blank responses file selected", wraplength=300)
        self.blank_file_path_label.pack(pady=10)

        # -------------------------
        # Concentration Conversion
        # -------------------------

        self.unit_frame = LabelFrame(self.main_frame, text="Concentration Settings")
        self.unit_frame.pack(padx=10, pady=5, fill="x")

        # For demonstration, let's define possible units:
        self.unit_choices = [
            "",        # blank → no conversion
            "nM",
            "µM",
            "mM",
            "M",
            "g/L",
            "mg/L",
            # ... add others as needed
        ]

        Label(self.unit_frame, text="From Unit:").pack(anchor='w')
        self.from_unit_var = StringVar()
        self.from_unit_var.set("")  # default is blank
        self.from_unit_menu = OptionMenu(self.unit_frame, self.from_unit_var, *self.unit_choices)
        self.from_unit_menu.pack(padx=10, fill='x')

        Label(self.unit_frame, text="To Unit:").pack(anchor='w')
        self.to_unit_var = StringVar()
        self.to_unit_var.set("")  # default is blank (no conversion)
        self.to_unit_menu = OptionMenu(self.unit_frame, self.to_unit_var, *self.unit_choices)
        self.to_unit_menu.pack(padx=10, fill='x')

        # Button to do the conversion
        self.convert_button = Button(
            self.unit_frame, 
            text="Convert Concentrations", 
            command=self.convert_concentrations
        )
        self.convert_button.pack(pady=5)

        # -------------------------
        # Run and Save
        # -------------------------

        # Run button
        self.run_button = Button(self.main_frame, text="Run Analysis", command=self.run_analysis)
        self.run_button.pack(pady=10)

        # Save results button
        self.save_as_button = Button(self.main_frame, text="Save Results", command=self.save_results, state=tk.DISABLED)
        self.save_as_button.pack(pady=10)


    # ---------------------------------------------------------
    # helper: show what goes into Analysis_DPV
    # ---------------------------------------------------------
    def _debug_dump(self, csv_path: str, n_lines: int = 12) -> None:
        print("\n=== DEBUG — first lines of temp CSV ===")
        with open(csv_path, "r", encoding="utf-16") as f:
            for i in range(n_lines):
                try:
                    print(f"{i:2}: {next(f).rstrip()}")
                except StopIteration:
                    break
        print("=== end preview =====================================\n")

    def _parse_peak_region_string(self, txt: str) -> dict | None:
        """
        Accept either:
        - Global windows:      "0.78-0.88"  or  "0.78-0.88,0.90-0.92"
        - Per-analyte windows: "HX:0.78-0.88; UA:0.32-0.40,0.82-0.92"
        - Explicit global:     "ALL:0.78-0.88"
        Returns dict like {"ALL":[(0.78,0.88)]} or {"HX":[...], "UA":[...]}
        """
        import re
        txt = txt.strip()
        if not txt:
            return None

        def parse_windows(ranges: str):
            windows = []
            # allow commas, spaces, semicolons between ranges
            for part in re.split(r'[,\s]+', ranges.strip().replace(";", ",")):
                part = part.strip()
                if not part:
                    continue
                if '-' in part:
                    try:
                        lo, hi = map(float, part.split('-', 1))
                        windows.append((lo, hi))
                    except ValueError:
                        pass
            return windows

        # ---- NEW: if user did NOT type ":" anywhere => treat as GLOBAL ----
        if ":" not in txt:
            wins = parse_windows(txt)
            if wins:
                regions = {"ALL": wins}
                print(f"[DBG] peak_regions parsed as GLOBAL: {regions}")
                return regions
            return None

        # ---- otherwise parse name:ranges pairs like before ----
        regions = {}
        for chunk in txt.split(';'):
            chunk = chunk.strip()
            if not chunk or ':' not in chunk:
                continue
            name, ranges = chunk.split(':', 1)
            name = name.strip()
            wins = parse_windows(ranges)
            if wins and name:
                regions[name] = wins

        print(f"[DBG] peak_regions parsed: {regions or None}")
        return regions or None


    def load_pssession(self, path: str) -> tuple[pd.DataFrame, list[str]]:
        """
        df      – numeric columns  V, µA, V_2, µA_2 …  (ready for Analysis_DPV)
        tokens  – one metadata token per curve, e.g.
                ['pLM_HX-D22_0µM_DPV', ...]
        """
        import json, re, os, pandas as pd

        def _defaults_from_filename(ps_path: str) -> tuple[str, str]:
            """
            Infer (electrode_default, analyte_default) from the session filename.

            Heuristics:
            - split filename on '.', '_' and whitespace (keep hyphens inside tokens)
            - electrode = last token BEFORE we hit a digit-bearing token (same logic as before)
            - analyte   = first "alpha-ish" token (len>=2, no digits) that is not electrode and not filler,
                        preferring tokens BEFORE the electrode.
            """
            base = os.path.basename(ps_path)
            base = re.sub(r"\.pssession$", "", base, flags=re.I)

            # strip leading "1." / "2." etc (common PalmSens export naming)
            base = re.sub(r"^\s*\d+\.", "", base).strip()

            # tokens (keep hyphen inside token; split on . _ whitespace)
            toks = [t for t in re.split(r"[._\s]+", base) if t]
            # drop pure numeric leading token(s)
            while toks and re.fullmatch(r"\d+", toks[0]):
                toks.pop(0)

            fillers = {
                "ALL", "DAYS", "DAY", "DATA", "MEAS", "MEASUREMENT",
                "PBS", "PB", "PBM", "BUFFER", "DONOR", "CTRL", "CONTROL",
                "DPV", "EIS", "CV", "SWV", "CA", "OCP",
            }

            # electrode: last token before first digit-bearing token
            electrode = "UNK"
            electrode_idx = None
            for i, tok in enumerate(toks):
                if any(ch.isdigit() for ch in tok):
                    break
                electrode = tok
                electrode_idx = i

            # analyte: prefer tokens before electrode
            def good_analyte(tok: str) -> bool:
                if any(ch.isdigit() for ch in tok):
                    return False
                if len(tok) < 2:
                    return False
                if tok.upper() in fillers:
                    return False
                return True

            analyte = "UNK"
            if electrode_idx is None:
                candidates = [t for t in toks if t != electrode and good_analyte(t)]
            else:
                pre  = toks[:electrode_idx]
                post = toks[electrode_idx + 1:]
                candidates_pre  = [t for t in pre  if t != electrode and good_analyte(t)]
                candidates_post = [t for t in post if t != electrode and good_analyte(t)]
                candidates = candidates_pre if candidates_pre else candidates_post

            if candidates:
                analyte = candidates[0].upper()

            return electrode, analyte

        def _token_from_title(title: str, default_electrode: str, default_analyte: str) -> tuple[str, str, str]:
            """
            Parse electrode, analyte(+optional day), concentration from a PalmSens measurement title.
            If title doesn't contain electrode/analyte (common!), fall back to file defaults.

            Returns (electrode, analyte_label, conc_str)
            """
            # strip leading "1." / "2." etc.
            t = re.sub(r'^\s*\d+\.\s*', '', title).strip()

            # electrode: last purely non-numeric dot-separated part before any digit-bearing part
            parts = [p.strip() for p in re.split(r'[._]', t) if p.strip()]
            electrode = "UNK"
            for tok in parts:
                if any(ch.isdigit() for ch in tok):
                    break
                electrode = tok

            # day detection (Day 10, D18, D22 etc.)
            dmatch = re.search(r'(?:DAY|D)\s*([0-9]{1,3})(?!\d)', t, flags=re.I)
            day_str = dmatch.group(1) if dmatch else None

            # concentration detection:
            # 1) normal: <number><unit> where unit in nM, µM/uM, mM
            conc_matches = list(re.finditer(r'(\d+(?:[.,]\d+)?)\s*([nµu]M|mM)\*?', t, flags=re.I))
            if conc_matches:
                m = conc_matches[-1]
                val = m.group(1).replace(',', '.')
                unit_raw = m.group(2)
                unit_raw_low = unit_raw.lower()
                if unit_raw_low.startswith(('µ', 'u')):
                    unit = 'µM'
                elif unit_raw_low.startswith('n'):
                    unit = 'nM'
                else:
                    unit = 'mM'
                conc_str = f"{val}{unit}"
            else:
                # 2) fallback: bare number like "100" or "100 [1]" → assume µM (better than forcing 0µM)
                nm = re.search(r'(\d+(?:[.,]\d+)?)', t)
                if nm:
                    val = nm.group(1).replace(',', '.')
                    conc_str = f"{val}µM"
                else:
                    conc_str = "0µM"

            # analyte detection near concentration (if present)
            analy = "UNK"
            bad_words = {"IN", "PBS", "PB", "PBM", "BUFFER", "DONOR", "T"}

            if conc_matches:
                m = conc_matches[-1]
                tail = t[m.end():]
                ama = re.search(r'([A-Za-z]{1,15})', tail)
                if ama:
                    cand = ama.group(1).upper()
                    if cand not in bad_words:
                        analy = cand

                if analy == "UNK":
                    pre = t[:m.start()]
                    bma = re.search(r'([A-Za-z]{1,15})[-_\s]*$', pre)
                    if bma:
                        cand = bma.group(1).upper()
                        if cand not in bad_words:
                            analy = cand

            # Only mark BUFFER/BLANK if explicitly stated (do NOT use "DAY" as blank heuristic)
            if analy == "UNK":
                if re.search(r"\b(BUFFER|PBS|PBM|PB)\b", t, flags=re.I):
                    analy = "BUFFER"
                elif re.search(r"\b(BLANK|CONTROL|CTRL)\b", t, flags=re.I):
                    analy = "BLANK"

            # apply fallbacks (this is the key fix)
            if electrode == "UNK" and default_electrode and default_electrode != "UNK":
                electrode = default_electrode
            if analy == "UNK" and default_analyte and default_analyte != "UNK":
                analy = default_analyte

            # append day if we have one and analyte isn't unknown
            if day_str and analy != "UNK":
                analy_label = f"{analy}-D{day_str}"
            else:
                analy_label = analy

            return electrode, analy_label, conc_str

        # ── pull JSON out of .pssession (UTF-16) ────────────────────────────────
        with open(path, "r", encoding="utf-16") as fh:
            txt = fh.read()

        l = txt.find("{")
        depth = 0
        r = None
        for i, ch in enumerate(txt[l:], l):
            depth += (ch == "{") - (ch == "}")
            if depth == 0:
                r = i
                break
        if r is None:
            raise ValueError("Cannot locate JSON header in session")

        sess = json.loads(txt[l:r + 1])

        # ---- NEW: infer defaults from filename (and optionally session Name) ----
        default_electrode, default_analyte = _defaults_from_filename(path)

        # if session has a helpful name/title, let it override analyte default
        sess_name = (sess.get("Name") or sess.get("Title") or "").strip()
        if sess_name:
            # if filename analyte is still UNK, try session name for analyte
            if default_analyte == "UNK":
                _, a2 = _defaults_from_filename(sess_name)
                if a2 != "UNK":
                    default_analyte = a2

        print(f"[DBG] session defaults: electrode={default_electrode!r} analyte={default_analyte!r}")

        # ── iterate over DPV measurements ───────────────────────────────────────
        cols, tokens = {}, []
        col_idx = 1

        for meas in sess.get("Measurements", []):
            # be permissive; accept anything that mentions DPV
            method_str = (meas.get("Method") or meas.get("Title") or meas.get("Name") or "")
            if "DPV" not in method_str.upper():
                continue

            title = meas.get("Title") or meas.get("Name") or ""
            electrode, analy_label, conc_str = _token_from_title(title, default_electrode, default_analyte)

            token = f"{electrode}_{analy_label}_{conc_str}_DPV"
            print(f"[DBG] meas title: {title!r}")
            print(f"[DBG] token produced: {token}")

            for curve in meas.get("Curves", []):
                raw = curve.get("RawDataArray") or {}
                X = raw.get("Potential") or raw.get("X")
                Y = raw.get("Current")   or raw.get("Y")

                if X is None or Y is None:
                    xb = curve.get("XAxisDataArray") or {}
                    yb = curve.get("YAxisDataArray") or {}
                    X  = xb.get("DataValues")
                    Y  = yb.get("DataValues")
                    if X and isinstance(X[0], dict):
                        X = [float(d["V"]) for d in X]
                        Y = [float(d["V"]) for d in Y]

                if X is None or Y is None or len(X) != len(Y):
                    raise ValueError("curve arrays missing or length mismatch")

                suf = "" if col_idx == 1 else f"_{col_idx}"
                cols[f"V{suf}"]  = X
                cols[f"µA{suf}"] = Y
                tokens.append(token)
                col_idx += 1

        if not cols:
            raise ValueError("No DPV curves found in session")

        df = pd.DataFrame(cols)
        print(f"→ Loaded {len(tokens)} curve(s), {len(df)} points each")
        return df, tokens

    
    def import_file(self):
        """
        Import a data file (CSV, Excel, or PalmSens session) and integrate metadata extraction for DPV measurements.
        """
        # Prompt user for file selection (CSV, Excel, or .pssession)
        self.filepath = filedialog.askopenfilename(
            filetypes=[
                ("All files", "*.*"),
                ("PalmSens session", "*.pssession"),
                ("CSV files", "*.csv"),
                ("Excel files", "*.xlsx;*.xls"),
            ]
        )
        if not self.filepath:
            # No file selected, exit early
            self.file_path_label.config(text="No file selected")
            self.analysis_results = None
            return

        # Update the GUI label to show the selected file path
        self.file_path_label.config(text=self.filepath)

        # 1) figure out which metadata fields to extract
        custom_fields = [
            f.strip() for f in 
            self.metadata_fields_entry.get().split(',')
            if f.strip()
        ]
        if not custom_fields:
            custom_fields = ["Electrode","Analytes","Concentration","Method"]

        ext = os.path.splitext(self.filepath)[1].lower()

        # ─────────────────────────── *.pssession* ────────────────────────────
        if ext == ".pssession":
            try:
                df, tokens = self.load_pssession(self.filepath)   # uses code above
                meta_entry = ",,".join(tokens)

                with tempfile.NamedTemporaryFile(
                    suffix=".csv", delete=False,
                    mode="w", encoding="utf-16", newline=""
                ) as tmp:
                    tmp.write("\n" * 3)
                    tmp.write(f"Metadata row: {meta_entry}\n")
                    tmp.write("Date and time measurement:\n")
                    df.to_csv(tmp, index=False, header=True)
                    file_to_pass = tmp.name

            except Exception as e:
                messagebox.showerror("Load Error", f"Could not parse session file:\n{e}")
                self.analysis_results = None
                return


        elif ext in ('.xlsx', '.xls'):
            # 0) read the sheet WITHOUT skipping rows (so we keep titles + V/µA row)
            df_raw = pd.read_excel(self.filepath,
                                engine='openpyxl',
                                header=None)

            # 1) split into:  (row-0) titles  (row-1) V/µA header  (row-2…) numeric data
            title_row   = df_raw.iloc[0]
            header_row  = df_raw.iloc[1].ffill()                      # 'V' / 'µA' repeats
            df          = df_raw.iloc[2:].reset_index(drop=True)
            df.columns  = [str(c) for c in header_row]                # keep 'V' 'µA' …

            # 2) make metadata token for every V/µA column-pair
            def parse_token(title: str) -> str:
                parts = str(title).split('.')
                elec  = parts[2] if len(parts) > 2 else ""            # → 'pLM'

                ana_match = re.search(
                    r'_(?:\d+x)?([\d.,]+uM|[\d.,]+mM)\s+([A-Za-z]+)',
                    str(title)
                )
                conc   = ana_match.group(1).replace(',', '.') if ana_match else ""
                analy  = ana_match.group(2) if ana_match else ""

                return f"{elec}_{analy}_{conc}_DPV"

            tokens       = [parse_token(c) for c in title_row[::2]]   # every 2nd cell
            meta_entry   = ",,".join(tokens)                          #  ,, → blank cell
            n_reps       = len(tokens)

            # 3) custom field list from GUI
            custom_fields = [
                f.strip() for f in self.metadata_fields_entry.get().split(',')
                if f.strip()
            ] or ["Electrode", "Analytes", "Concentration", "Method"]

            # 4) write a temporary UTF-16 CSV identical to the .pssession layout
            with tempfile.NamedTemporaryFile(
                    suffix='.csv',
                    delete=False,
                    mode='w',
                    encoding='utf-16',
                    newline=''
            ) as tmp:
                tmp.write("\n"*3)
                tmp.write(f"Metadata row: {meta_entry}\n")
                tmp.write("Date and time measurement:\n")
                df.to_csv(tmp, sep=',', decimal='.', index=False, header=True)
                tmp_excel_csv = tmp.name

                # ------------ EXCEL DEBUG ---------------------------------------
                print("\n=== EXCEL IMPORT DEBUG ===")
                print("Original Excel file :", self.filepath)
                print("title_row (first 6) :", list(title_row[:6]))
                print("header_row (first 6):", list(header_row[:6]))
                print("DataFrame shape     :", df.shape)
                print("custom_fields       :", custom_fields)
                print("n_reps detected     :", n_reps)
                print("meta_entry written  :", meta_entry)
                print("temporary CSV path  :", tmp_excel_csv)
                print("=== END EXCEL DEBUG ===\n")
                # -----------------------------------------------------------------

            file_to_pass = tmp_excel_csv
        # ────────────────────────────────────────────────────────────────────────────────

        else:
            # every other file type goes through unchanged
            file_to_pass = self.filepath

        # ------------------------------------------------------------------
        # build peak_regions from the GUI text-field
        # ------------------------------------------------------------------
        self.peak_regions = self._parse_peak_region_string(self.peak_entry.get())

        # ------------- preview right before handing to Analysis_DPV ------------
        print("\n>>> Hand-off to Analysis_DPV")
        print("peak_regions :", self.peak_regions)
        print("Preview of CSV passed to Analysis_DPV (first 10 lines):")
        with open(file_to_pass, encoding='utf-16') as fh:
            for _ in range(10):
                line = fh.readline()
                if not line:
                    break
                print(line.rstrip())
        print(">>> END PREVIEW\n")
        # -----------------------------------------------------------------------

        # finally call the unchanged DPV loader
        self.analysis_results = Analysis_DPV(
            file_to_pass,
            metadata_fields=custom_fields,
            peak_regions=self.peak_regions
        )

        if not self.analysis_results:
            messagebox.showwarning(
                "Load Failure",
                "Could not analyze the selected file.\n"
                "Please check the file format and metadata."
            )
        else:
            self.save_as_button.config(state=tk.NORMAL)
        # ─────────────────────────────────  END OF BLOCK  ─────────────────────────────

    def import_blank_file(self):
        """
        Prompt user for a blank responses file, load it,
        then re-run Analysis_DPV with blank_responses so LOD is updated.
        """
        self.blank_filepath = filedialog.askopenfilename(
            filetypes=[("CSV files", "*.csv"), ("Excel files", "*.xlsx;*.xls")]
        )
        if self.blank_filepath:
            self.blank_file_path_label.config(text=self.blank_filepath)

            # If we already have a main data file, let's re-run analysis with blank
            if self.filepath:
                blank_responses = self.load_blank_responses(self.blank_filepath)
                self.analysis_results = Analysis_DPV(
                    self.filepath,
                    blank_responses=blank_responses
                )
                if not self.analysis_results:
                    messagebox.showwarning(
                        "Blank Analysis Failed",
                        "Could not analyze data with the provided blank. Check your file."
                    )
                else:
                    messagebox.showinfo(
                        "Blank Loaded",
                        "Blank responses file imported and analysis updated for LOD."
                    )
                    # Optionally enable "Save Results" if you'd like
                    self.save_as_button.config(state=tk.NORMAL)
            else:
                messagebox.showinfo(
                    "No Main File",
                    "You selected a blank file, but haven't imported a main file yet."
                )
        else:
            self.blank_file_path_label.config(text="No blank responses file selected")


    def change(self, *args):
        # Logic to handle changes in dropdown, if needed
        pass

    def convert_concentrations(self):
        """
        Convert the concentration in parsed_metadata from the chosen
        'from_unit' to 'to_unit', if the user picked something.
        """

        def unify_micro_symbol(unit_str):
            """
            If unit_str is 'uM', rewrite it to 'µM' so that
            everything in the code sees 'µM' as the standard micro symbol.
            """
            if unit_str == 'uM':
                return 'µM'
            return unit_str

        def convert_concentration(value, from_unit, to_unit):
            """
            Convert 'value' (float) from 'from_unit' to 'to_unit'.
            Return the converted float.
            """

            # First, unify the from_unit and to_unit (so 'uM' becomes 'µM')
            from_unit = unify_micro_symbol(from_unit)
            to_unit   = unify_micro_symbol(to_unit)

            # If either from_unit or to_unit is blank, or they are the same, do nothing
            if not from_unit or not to_unit or (from_unit == to_unit):
                return value

            # Dictionary for factor from each unit to M
            to_m_factor = {
                'nM': 1e-9,
                'µM': 1e-6,   # We can remove 'uM' if we unify them anyway
                'mM': 1e-3,
                'M':  1.0
            }

            # If either unit is missing from the dictionary, skip
            if from_unit not in to_m_factor or to_unit not in to_m_factor:
                return value

            # Convert from from_unit => M
            in_molar = value * to_m_factor[from_unit]

            # Convert from M => to_unit
            result = in_molar / to_m_factor[to_unit]
            return result

        from_unit = self.from_unit_var.get().strip()
        to_unit   = self.to_unit_var.get().strip()

        if not self.analysis_results:
            messagebox.showwarning(
                "No Data", 
                "Please run or load data first before converting concentrations."
            )
            return

        parsed_metadata = self.analysis_results.get('parsed_metadata', None)
        if parsed_metadata is None:
            messagebox.showwarning(
                "No Metadata", 
                "No parsed_metadata found in analysis results."
            )
            return

        # If user didn't pick or if same unit, do nothing
        if (not from_unit) or (not to_unit) or (from_unit == to_unit):
            messagebox.showinfo("Info", "No valid conversion was selected.")
            return

        import re

        count_converted = 0
        for meta in parsed_metadata:
            # e.g. meta['Concentration'] = "50uM", "100µM", "10.0"
            conc_str = meta['Concentration']

            # Extract numeric portion
            match = re.match(r"(\d+\.?\d*)", conc_str)
            if not match:
                continue  # skip if we can't parse

            numeric_val = float(match.group(1))

            # Now do the conversion
            new_val = convert_concentration(numeric_val, from_unit, to_unit)

            # Store as e.g. "5.0µM"
            meta['Concentration'] = f"{new_val:.3g}{to_unit}"
            count_converted += 1

        messagebox.showinfo(
            "Conversion Complete",
            f"Converted {count_converted} metadata entries from {from_unit} to {to_unit}."
        )
        
    def generate_peak_report_page(self, save_path=None, selected_indices=None):
        """
        Generate a single PDF or PNG page like the OriginLab report
        with:
        - title and metadata
        - corrected DPV plot
        - table of peaks
        """

        import matplotlib.pyplot as plt
        import matplotlib.gridspec as gridspec
        from matplotlib import image as mpimg
        import matplotlib.patches as patches

        # ───────────────────────────────────────────────
        # STEP 1 - Generate plot
        # ───────────────────────────────────────────────

        temp_dir = tempfile.mkdtemp()
        plot_path = os.path.join(temp_dir, "corrected_plot.png")

        # Create the corrected baseline plot as a separate image file
        self.plot_data_array_with_corrected_baseline(
            self.analysis_results['data_array'],
            self.analysis_results['headers'],
            self.analysis_results['parsed_metadata'],
            plot_path,
            selected_indices
        )

        # Read that plot back in as an image
        plot_img = mpimg.imread(plot_path)

        # ───────────────────────────────────────────────
        # STEP 2 - Create new figure for the whole report
        # ───────────────────────────────────────────────

        fig = plt.figure(figsize=(8.5, 11))  # US letter size

        # Three rows: Title, Plot, Table
        gs = gridspec.GridSpec(
            3, 1,
            height_ratios=[0.15, 0.55, 0.30],
            hspace=0.5
        )

        # ───────── TITLE PANEL ─────────
        ax_title = plt.subplot(gs[0])
        ax_title.axis("off")

        title_text = (
            "Peak Analysis Report\n\n"
            f"File: {os.path.basename(self.filepath)}\n"
            f"Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n"
        )
        ax_title.text(
            0.0, 1.0,
            title_text,
            fontsize=10,
            va='top',
            ha='left',
            family='monospace'
        )

        # ───────── PLOT PANEL ─────────
        ax_img = plt.subplot(gs[1])
        ax_img.imshow(plot_img)
        ax_img.axis("off")

        # Add a border around the image for clarity
        ax_img.add_patch(
            patches.Rectangle(
                (0, 0),
                plot_img.shape[1],
                plot_img.shape[0],
                linewidth=1,
                edgecolor='black',
                facecolor='none'
            )
        )

        # ───────── TABLE PANEL ─────────
        ax_table = plt.subplot(gs[2])
        ax_table.axis("off")

        # If user picked plots, filter peaks accordingly
        peak_table_all = self.analysis_results.get("results", [])

        if selected_indices is None:
            peak_table = peak_table_all
        else:
            # Only keep peaks belonging to selected curves
            selected_curve_indices = set(idx // 2 for idx in selected_indices)
            peak_table = [
                row for row in peak_table_all
                if row['Entry'] in selected_curve_indices
            ]


        if not peak_table:
            table_text = "No peaks found."
            ax_table.text(
                0, 1,
                table_text,
                va='top',
                ha='left',
                fontsize=10
            )
        else:
            # Construct table rows
            headers = [
                "Index", "Analyte", "Conc.",
                "Peak Voltage (V)", "Peak Height (µA)", "FWHM (V)"
            ]

            rows = []
            for idx, row in enumerate(peak_table, start=1):
                analyte = row.get("Analytes", "")
                conc = row.get("Concentration", "")
                voltage = f"{row.get('Peak Voltage', float('nan')):.4g}"
                height = f"{row.get('Adjusted Peak Current', float('nan')):.4g}"
                fwhm = row.get("FWHM")
                fwhm_str = f"{fwhm:.5f}" if fwhm is not None and not np.isnan(fwhm) else "-"

                rows.append([
                    str(idx),
                    analyte,
                    conc,
                    voltage,
                    height,
                    fwhm_str
                ])

            # Build table
            table = ax_table.table(
                cellText=rows,
                colLabels=headers,
                loc='center',
                cellLoc='center',
                colLoc='center'
            )
            table.auto_set_font_size(False)
            table.set_fontsize(9)

            # Adjust column widths
            for k, cell in table.get_celld().items():
                cell.set_edgecolor('black')
                cell.set_linewidth(0.3)

            table.scale(1.2, 1.5)

        # ───────── Save the entire page ─────────
        if save_path is None:
            save_path = os.path.join(tempfile.gettempdir(), "peak_report.pdf")

        fig.tight_layout()
        fig.savefig(save_path, dpi=300, bbox_inches='tight')
        plt.close(fig)

        print(f"Peak report saved to: {save_path}")
        messagebox.showinfo("Report Saved", f"Peak report saved to:\n{save_path}")


    def perform_peak_report_analysis(self, filepath, selected_indices=None):
        """
        Generates a single-page PDF/PNG report.
        """
        if not self.analysis_results:
            messagebox.showwarning(
                "No Data",
                "Please import a file first. No analysis results available."
            )
            return

        # Let user choose where to save
        filetypes = [("PDF files", "*.pdf"), ("PNG files", "*.png")]
        save_path = filedialog.asksaveasfilename(
            title="Save Peak Report",
            defaultextension=".pdf",
            filetypes=filetypes
        )
        if not save_path:
            return

        # Pass selected_indices to the report generator
        self.generate_peak_report_page(save_path, selected_indices)

    def run_analysis(self):
        if not self.filepath:
            # Always refresh peak_regions from the text field so re-import is not required
            self.peak_regions = self._parse_peak_region_string(self.peak_entry.get())
            messagebox.showwarning("Warning", "Please select a file first.")
            return

        analysis_option = self.clicked.get()

        if analysis_option == "DPV analysis":
            # Use existing data or do a specialized step
            self.perform_dpv_analysis(self.filepath)

        elif analysis_option in [
            "Plot Data Array",
            "Plot Data Array with Corrected Baseline",
            "Plot Concentrations vs Mean Peak Currents",
            "Analyze Peak Currents",
            "Observed vs Expected Concentration",
            "Residual vs Potential Plot",
        ]:
            # Now, do not re-run. Just ensure we have something in self.analysis_results
            if not self.analysis_results:
                messagebox.showwarning("No Data", "Please import a file first.")
                return

            # open the plot selection window based on the analysis option
            self.open_plot_selection_window(
                analysis_option,
                self.analysis_results['headers'],
                self.analysis_results['data_array']
            )

        elif analysis_option == "LOD Analysis":
            self.perform_lod_analysis(self.filepath)

        elif analysis_option == "T-test Analysis":
            self.perform_t_test_analysis(self.filepath)

        elif analysis_option == "Peak Deconvolution":
            # open the same plot-picker UI
            if not self.analysis_results:
                messagebox.showwarning("No Data", "Please import a file first.")
                return
            self.open_plot_selection_window(
                analysis_option,
                self.analysis_results['headers'],
                self.analysis_results['data_array']
            )

        elif analysis_option == "Generate Peak Report":
            # Open the plot selection window for the report
            self.open_plot_selection_window(
                analysis_option,
                self.analysis_results['headers'],
                self.analysis_results['data_array']
            )

        elif analysis_option == "Residual vs Potential Plot":
            # Open the plot selection window for the report
            self.open_plot_selection_window(
                analysis_option,
                self.analysis_results['headers'],
                self.analysis_results['data_array']
            )

        else:
            print(f"Running {analysis_option} on file {self.filepath}")
            # Implement call to other analysis functions here

        # Enable "Save Results" if we have data
        if self.analysis_results:
            self.save_as_button.config(state=tk.NORMAL)


    def perform_dpv_analysis(self, filepath):
        """
        Formerly ran Analysis_DPV; now we just do something special with the
        already-loaded data, e.g. display results.
        """
        if not self.analysis_results:
            messagebox.showwarning(
                "No Data",
                "Please import a file first. No analysis results available."
            )
            return

        # We already have self.analysis_results from import_file
        self.display_results(self.analysis_results)
        return self.analysis_results

    def perform_lod_analysis(self, filepath):
        """
        If we re-run inside import_blank_file, we don't need to call
        Analysis_DPV again. Just do anything special needed for LOD display.
        """
        if not self.analysis_results:
            messagebox.showwarning("No Data", "No analysis results to display.")
            return

        # Now just display the LOD portion of self.analysis_results
        self.display_lod_results(self.analysis_results)
        return self.analysis_results

    def perform_t_test_analysis(self, filepath):
        """
        Similarly, do not re-run Analysis_DPV. Just use self.analysis_results.
        """
        if not self.analysis_results:
            messagebox.showwarning(
                "No Data",
                "Please import a file first. No analysis results available."
            )
            return

        # Possibly do extra T-test steps if needed
        self.display_t_test_results(self.analysis_results)
        return self.analysis_results
    
    # def _windows_for_analyte(self, analyte_label: str):
    #     """
    #     Return the window‐list for this analyte, or for the special key 'all'
    #     (case‐insensitive) if present.  This lets you write ALL:0.65-0.90
    #     and have it apply to every curve.
    #     """
    #     if not self.peak_regions:
    #         return None

    #     # 1) case‐insensitive 'all' catch-all
    #     for key, winlist in self.peak_regions.items():
    #         if key.lower() == "all":
    #             return winlist

    #     # 2) otherwise, look for a matching analyte key
    #     for key, winlist in self.peak_regions.items():
    #         if key.lower() in analyte_label.lower():
    #             return winlist

    #     return None

    def _windows_for_analyte(self, analyte: str):
        """
        Returns windows for analyte, but if a global key exists it ALWAYS wins.

        Global keys supported (case-insensitive):
        ALL, *, GLOBAL
        """
        import re

        regions = getattr(self, "peak_regions", None)
        if not regions:
            return None

        # normalize region keys once
        reg_up = {str(k).upper().strip(): v for k, v in regions.items()}

        # ---- GLOBAL ALWAYS APPLIES ----
        for gk in ("ALL", "*", "GLOBAL"):
            if gk in reg_up:
                return reg_up[gk]

        # ---- if no global: do analyte matching ----
        if analyte is None:
            return None

        raw = str(analyte).strip()
        if not raw:
            return None

        # if token contains underscores like "pLM_HX-D22" -> take last chunk
        if "_" in raw:
            raw = raw.split("_")[-1]

        a_up = raw.upper().strip()

        # strip day suffix: HX-D10 / HX_D10 / HX DAY 10 -> HX
        a_base = re.sub(r'(?i)(?:[-_\s]*(?:DAY|D)\s*\d{1,3})\b', '', a_up).strip()

        if a_up in reg_up:
            return reg_up[a_up]
        if a_base in reg_up:
            return reg_up[a_base]

        return None


    
    def _show_deconv_results_table(self, peak_dicts):
        """
        Render a ttk.Treeview table:
            Entry | Curve | Analyte | Peak | Center (V) | Amplitude (µA) | Width (V)

        Each row corresponds to ONE Gaussian (so every curve produces 2 rows).
        """
        import tkinter as tk
        from tkinter import ttk

        if not peak_dicts:
            tk.messagebox.showinfo("No data", "Nothing to show.")
            return

        # ─────── create window & basic widgets ──────────────────────────────────
        win = tk.Toplevel(self.master)
        win.title("Peak-deconvolution table")

        frame = ttk.Frame(win, padding=4)
        frame.pack(fill="both", expand=True)

        # NOTE: added "entry" as first column
        cols = ("entry", "curve", "analyte", "peak", "center", "amp", "width")
        tree = ttk.Treeview(frame, columns=cols, show="headings", height=12)

        # prettier column headers
        hdr_text = {
            "entry":  "Entry",
            "curve":  "Curve",
            "analyte": "Analyte",
            "peak":   "Peak #",
            "center": "Center (V)",
            "amp":    "Amplitude (µA)",
            "width":  "Width (V)",
        }

        for c in cols:
            tree.heading(c, text=hdr_text[c])
            # give curve label a bit more room
            if c == "curve":
                width = 200
            elif c == "entry":
                width = 60
            elif c in ("center", "amp", "width"):
                width = 120
            else:
                width = 90
            tree.column(c, anchor="center", width=width)

        vsb = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        hsb = ttk.Scrollbar(frame, orient="horizontal", command=tree.xview)
        tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

        tree.grid(row=0, column=0, sticky="nsew")
        vsb.grid(row=0, column=1, sticky="ns")
        hsb.grid(row=1, column=0, sticky="ew")

        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)

        # ─────── populate rows: one per Gaussian ────────────────────────────────
        for rec in peak_dicts:
            entry_idx = rec.get("Entry", "?")
            label     = rec.get("Label", f"Entry {entry_idx}")
            analyte   = rec.get("Analytes", "")

            # Peak 1
            tree.insert(
                "", "end",
                values=(
                    entry_idx,
                    label,
                    analyte,
                    1,
                    f"{rec['Center1']:.5f}",
                    f"{rec['Amp1']:.5g}",
                    f"{rec['Width1']:.5f}",
                )
            )
            # Peak 2
            tree.insert(
                "", "end",
                values=(
                    entry_idx,
                    label,
                    analyte,
                    2,
                    f"{rec['Center2']:.5f}",
                    f"{rec['Amp2']:.5g}",
                    f"{rec['Width2']:.5f}",
                )
            )


    def perform_peak_deconvolution(self, filepath, selected_indices):
        """
        Robust 2-peak deconvolution for overlapped DPV peaks.

        Key changes vs earlier versions:
        - SEEDING BRANCH: decide if dominant peak is early or late, then force 2nd peak
        to be searched on the opposite side using a residual (main peak subtracted).
        - FINAL FIT is simultaneous (Offset + G1 + G2), but with HARD width caps tied to
        center separation, to prevent "blanket Gaussian covers whole region".
        - Offset bounds are tight (since we re-zero inside the window).
        - Smoothing window reduced to avoid merging peaks in sparse DPV sampling.
        """
        import numpy as np
        import matplotlib.pyplot as plt
        from lmfit import Model, Minimizer
        from lmfit.models import ConstantModel
        from scipy.signal import savgol_filter, find_peaks, peak_widths
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from tkinter import Toplevel, messagebox
        from scipy import sparse
        from scipy.sparse.linalg import spsolve

        data    = self.analysis_results['data_array']
        meta    = self.analysis_results['parsed_metadata']
        regions = getattr(self, "peak_regions", None)

        n_cols   = data.shape[1]
        n_curves = n_cols // 2

        print(f"[DBG] deconv: total curves in data = {n_curves} (cols={n_cols})")
        print(f"[DBG] deconv: selected_indices raw = {selected_indices}")

        # ---- normalize selected_indices -----------------------------------------
        if not selected_indices:
            selected_indices = list(range(0, n_cols, 2))
        else:
            idxs = [int(i) for i in selected_indices]

            # If user passed curve numbers (0..n_curves-1), convert to column indices.
            if any(i % 2 == 1 for i in idxs) and (max(idxs, default=-1) < n_curves):
                idxs = [i * 2 for i in idxs]

            idxs = [i - (i % 2) for i in idxs]               # snap to even
            idxs = [i for i in idxs if 0 <= i <= n_cols-2]   # clamp
            selected_indices = sorted(set(idxs))

        print(f"[DBG] deconv: selected_indices normalized = {selected_indices}")
        print(f"[DBG] deconv: entries = {[i//2 for i in selected_indices]}")

        # ---------------- baseline ------------------------------------------------
        def baseline_als(y, lam=1e5, p=0.01, niter=10):
            L = len(y)
            D = sparse.csc_matrix(np.diff(np.eye(L), 2))
            w = np.ones(L)
            for _ in range(niter):
                W = sparse.spdiags(w, 0, L, L)
                z = spsolve(W + lam * D.dot(D.T), w * y)
                w = p * (y > z) + (1 - p) * (y < z)
            return z

        # ---------------- gaussian ------------------------------------------------
        def gauss(x, amp, cen, wid):
            wid = max(1e-12, float(wid))
            return amp * np.exp(-(x - cen) ** 2 / (2.0 * wid ** 2))

        # ---------------- smoothing for seeding ----------------------------------
        def smooth_for_seeding(y):
            n = y.size
            if n < 5:
                return y.copy(), None, None
            odd = n if (n % 2 == 1) else (n - 1)
            win = min(7, odd)     # IMPORTANT: avoid 11; it merges peaks in sparse DPV
            poly = min(2, win - 2)
            return savgol_filter(y, window_length=win, polyorder=poly, mode="interp"), win, poly

        def sigma_from_peakwidth(y_s, V, i, span, dv):
            try:
                w_samp = float(peak_widths(y_s, [int(i)], rel_height=0.5)[0][0])
                fwhm_v = w_samp * dv
                return max(1e-6, fwhm_v / 2.354820045)
            except Exception:
                return max(1e-6, span / 12.0)

        # ---------------- final model (offset + two gaussians) --------------------
        offset = ConstantModel(prefix="b_")  # b_c
        g1 = Model(lambda x, amp1, cen1, wid1: gauss(x, amp1, cen1, wid1), prefix="g1_")
        g2 = Model(lambda x, amp2, cen2, wid2: gauss(x, amp2, cen2, wid2), prefix="g2_")
        model = offset + g1 + g2

        out = []

        for idx in selected_indices:
            entry = idx // 2

            # ------ metadata & label ---------------------------------------------
            meta_entry   = meta[entry] if entry < len(meta) else {}
            analyte_name = meta_entry.get("Analytes", f"Entry {entry}") or "UNK"
            conc_str     = meta_entry.get("Concentration", "")
            label_data   = f"{analyte_name} – {conc_str}" if conc_str else analyte_name

            # ------ load full curve ----------------------------------------------
            V_full = data[:, idx]
            I_full = data[:, idx + 1]
            keep   = ~np.isnan(V_full) & ~np.isnan(I_full)
            V_full, I_full = V_full[keep], I_full[keep]

            if V_full.size < 7:
                print(f"[DBG] SKIP entry {entry}: <7 points after NaN filter ({V_full.size}) label={label_data!r}")
                continue

            # 1) GLOBAL baseline on full curve
            try:
                base = baseline_als(I_full)
            except Exception as e:
                print(f"[DBG] SKIP entry {entry}: baseline_als failed: {e}")
                continue

            Y_full = I_full - base

            # 2) Determine window(s)
            wins = self._windows_for_analyte(analyte_name) if regions else None
            print(f"[DBG] entry {entry:02d} idx={idx:02d} label={label_data!r} analyte={analyte_name!r} wins={wins} regions={'yes' if regions else 'no'}")

            if regions and wins is None:
                print(f"[DBG] entry {entry:02d}: no window found -> using FULL curve")
                wins = None

            # 3) Crop FIRST
            if wins:
                mask = np.logical_or.reduce([(V_full >= lo) & (V_full <= hi) for lo, hi in wins])
                n_in = int(mask.sum())
                print(f"[DBG] entry {entry:02d}: window points before={V_full.size} after={n_in}")
                if n_in < 7:
                    print(f"[DBG] SKIP entry {entry:02d}: too few points in window ({n_in})")
                    messagebox.showwarning("Peak Deconvolution", f"{label_data}:\nToo few points in selected window ({n_in}).")
                    continue
                V = V_full[mask]
                Y = Y_full[mask]
            else:
                V = V_full
                Y = Y_full

            # 4) Re-zero inside the window
            Y = Y - np.nanmin(Y)

            n = V.size
            vmin, vmax = float(np.min(V)), float(np.max(V))
            span = max(1e-12, vmax - vmin)
            dv = float(np.median(np.diff(V))) if V.size > 2 else span
            dv = max(dv, 1e-12)

            Ys, win_used, poly_used = smooth_for_seeding(Y)
            y_max = float(np.nanmax(Ys)) if Ys.size else 0.0

            # ---- Peak candidates on smoothed curve
            prom = max(1e-6, 0.02 * y_max)
            pk, _ = find_peaks(Ys, prominence=prom, distance=2)

            # Dominant peak index
            if pk.size > 0:
                i_main = int(pk[np.argmax(Ys[pk])])
            else:
                i_main = int(np.argmax(Ys))

            c_main = float(V[i_main])
            a_main = float(max(0.0, Ys[i_main]))
            s_main = sigma_from_peakwidth(Ys, V, i_main, span, dv)

            # Decide if dominant peak is early or late
            mid_v = 0.5 * (vmin + vmax)
            dominant_is_left = (c_main <= mid_v)

            # Make a quick main-peak "template" to create a residual for picking peak 2
            # Keep this template NARROW to avoid erasing the other peak.
            s_main_t = min(s_main, span / 10.0)
            main_template = gauss(V, a_main, c_main, s_main_t)
            resid_seed = np.clip(Ys - main_template, 0.0, None)

            # Force peak 2 to be searched on the opposite side of the dominant peak
            if dominant_is_left:
                side_mask = V > (c_main + max(2.0*dv, 0.02*span))
            else:
                side_mask = V < (c_main - max(2.0*dv, 0.02*span))

            if np.any(side_mask):
                i2 = int(np.argmax(resid_seed[side_mask]))
                i2 = int(np.where(side_mask)[0][i2])
            else:
                # fallback if mask is empty
                i2 = int(np.argmax(resid_seed))

            c_2 = float(V[i2])
            a_2 = float(max(0.0, resid_seed[i2]))
            s_2 = sigma_from_peakwidth(resid_seed, V, i2, span, dv)

            # If residual is tiny (second peak very hidden), fallback to "second best" in pk
            if a_2 < 0.10 * y_max and pk.size >= 2:
                top2 = pk[np.argsort(Ys[pk])[-2:]]
                j = int(top2[0]) if int(top2[1]) == i_main else int(top2[1])
                c_2 = float(V[j])
                a_2 = float(max(0.0, Ys[j]))
                s_2 = sigma_from_peakwidth(Ys, V, j, span, dv)

            # Order left/right for stable reporting
            if c_main <= c_2:
                c1, a1, s1 = c_main, a_main, s_main
                c2, a2, s2 = c_2,   a_2,   s_2
            else:
                c1, a1, s1 = c_2,   a_2,   s_2
                c2, a2, s2 = c_main, a_main, s_main

            # -------- HARD anti-blanket constraints derived from peak separation ----
            delta = max(1e-12, abs(c2 - c1))
            # If a Gaussian is wider than ~60% of the separation, it WILL start "covering both".
            wmax_sep = max(3.0 * dv, 0.60 * delta)

            # Also cap by a fraction of full span
            wmax_span = 0.25 * span

            # Final per-peak max widths
            wmin = max(1e-6, 0.5 * dv)
            wmax1 = max(2.0*wmin, min(wmax_sep, wmax_span, 6.0*s1))
            wmax2 = max(2.0*wmin, min(wmax_sep, wmax_span, 6.0*s2))

            # Center bounds near seeds
            delta_c = max(3.0 * dv, 0.15 * span)

            # Tight offset bounds (re-zeroed)
            off_cap = 0.05 * max(1e-12, y_max)

            amp_cap = 10.0 * max(1e-12, y_max)

            # ---- build params
            params = model.make_params(
                b_c=0.0,
                g1_amp1=max(0.0, a1), g1_cen1=c1, g1_wid1=max(wmin, min(s1, wmax1)),
                g2_amp2=max(0.0, a2), g2_cen2=c2, g2_wid2=max(wmin, min(s2, wmax2)),
            )

            params["b_c"].min = -off_cap
            params["b_c"].max =  off_cap

            params["g1_amp1"].min = 0.0
            params["g2_amp2"].min = 0.0
            params["g1_amp1"].max = amp_cap
            params["g2_amp2"].max = amp_cap

            params["g1_cen1"].min = max(vmin, c1 - delta_c)
            params["g1_cen1"].max = min(vmax, c1 + delta_c)
            params["g2_cen2"].min = max(vmin, c2 - delta_c)
            params["g2_cen2"].max = min(vmax, c2 + delta_c)

            params["g1_wid1"].min = wmin
            params["g2_wid2"].min = wmin
            params["g1_wid1"].max = wmax1
            params["g2_wid2"].max = wmax2

            # Separation penalty to avoid collapse
            sep_min = max(2.0 * dv, 0.01 * span)

            def resid_fn(p):
                yhat = model.eval(p, x=V)
                res = (yhat - Y)

                d = p["g2_cen2"].value - p["g1_cen1"].value
                pen_sep = max(0.0, sep_min - d) * (20.0 * max(1e-12, y_max))

                # Additional penalty if widths try to sit at their max (blanket tendency)
                pen_w = 0.0
                pen_w += max(0.0, p["g1_wid1"].value - 0.90 * wmax1) * (10.0 * y_max)
                pen_w += max(0.0, p["g2_wid2"].value - 0.90 * wmax2) * (10.0 * y_max)

                return np.concatenate([res, np.array([pen_sep + pen_w])])

            # ---- fit
            print(f"[DBG] entry {entry:02d}: seeds c1={c1:.5f} c2={c2:.5f} delta={delta:.5f} "
                f"wmax1={wmax1:.5f} wmax2={wmax2:.5f} dominant_is_left={dominant_is_left}")

            try:
                minner = Minimizer(resid_fn, params)
                result = minner.minimize(method="leastsq")
            except Exception as e:
                print(f"[DBG] SKIP entry {entry:02d}: fit failed for {label_data!r}: {e}")
                messagebox.showwarning("Fit Error", f"{label_data}:\n{e}")
                continue

            r = result.params

            out.append({
                "Entry"   : entry,
                "Label"   : label_data,
                "Analytes": analyte_name,
                "Concentration": conc_str,
                "Center1" : r["g1_cen1"].value,
                "Amp1"    : r["g1_amp1"].value,
                "Width1"  : r["g1_wid1"].value,
                "Center2" : r["g2_cen2"].value,
                "Amp2"    : r["g2_amp2"].value,
                "Width2"  : r["g2_wid2"].value,
            })

            # ✅ make results available to Save Results
            self.deconv_results = out
            if isinstance(self.analysis_results, dict):
                self.analysis_results["deconv_results"] = out

            # ---- plot
            b  = r["b_c"].value
            c1f, a1f, s1f = r["g1_cen1"].value, r["g1_amp1"].value, r["g1_wid1"].value
            c2f, a2f, s2f = r["g2_cen2"].value, r["g2_amp2"].value, r["g2_wid2"].value

            g1_curve = gauss(V, a1f, c1f, s1f)
            g2_curve = gauss(V, a2f, c2f, s2f)

            fig, ax = plt.subplots(figsize=(5, 3))
            ax.plot(V, Y, label=label_data)
            ax.plot(V, np.full_like(V, b), ":", label="Offset")
            ax.plot(V, g1_curve, "--", label="Gaussian 1")
            ax.plot(V, g2_curve, "--", label="Gaussian 2")

            ax.set_xlabel("Potential (V)")
            ax.set_ylabel("Current (µA)")
            ax.legend()

            win_plot = Toplevel(self.master)
            win_plot.title(f"Peak Deconvolution (branch-robust): {label_data}")
            FigureCanvasTkAgg(fig, master=win_plot).get_tk_widget().pack(fill="both", expand=True)

        print(f"[DBG] deconv: finished. results={len(out)} curves")

        if out:
            self._show_deconv_results_table(out)
        else:
            messagebox.showinfo("Peak Deconvolution", "No curves produced deconvolution results. Check console [DBG] lines.")


    def save_results(self):
        import os
        import datetime
        import pandas as pd
        import tkinter as tk
        from tkinter import filedialog, messagebox

        if not self.analysis_results:
            messagebox.showerror("No Results", "No results to save.")
            return

        method = getattr(self, "last_analysis_option", None) or self.clicked.get()

        save_directory = filedialog.askdirectory()
        if not save_directory:
            return

        file_name = tk.simpledialog.askstring("File Name", "Enter the file name (no extension):")
        if not file_name:
            return

        if not file_name.lower().endswith(".xlsx"):
            file_name += ".xlsx"

        save_path = os.path.join(save_directory, file_name)

        # ---------- gather what we want to save ----------
        sheets = {}

        # Info always
        sheets["Info"] = pd.DataFrame([{
            "Saved at": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            "Analysis method": method,
        }])

        # Peak Deconvolution
        if method == "Peak Deconvolution":
            deconv = getattr(self, "deconv_results", None)
            if (not deconv) and isinstance(self.analysis_results, dict):
                deconv = self.analysis_results.get("deconv_results")

            if not deconv:
                messagebox.showerror(
                    "Nothing to save",
                    "Peak Deconvolution was selected, but no deconvolution results were found.\n\n"
                    "Fix: ensure perform_peak_deconvolution sets self.deconv_results = out"
                )
                return

            rows = []
            for rec in deconv:
                entry = rec.get("Entry", "")
                curve = rec.get("Label", "")
                analy = rec.get("Analytes", "")
                conc  = rec.get("Concentration", "")

                for peak_i in (1, 2):
                    rows.append({
                        "Entry": entry,
                        "Curve": curve,
                        "Analyte": analy,
                        "Concentration": conc,
                        "Peak": peak_i,
                        "Center (V)": rec.get(f"Center{peak_i}", ""),
                        "Amplitude (µA)": rec.get(f"Amp{peak_i}", ""),
                        "Width (V)": rec.get(f"Width{peak_i}", ""),
                    })

            sheets["Deconvolution"] = pd.DataFrame(rows)

        # Standard DPV summary (optional extra sheet if present)
        if isinstance(self.analysis_results, dict) and "mean_peak_currents" in self.analysis_results:
            mean = self.analysis_results.get("mean_peak_currents", {}) or {}
            std  = self.analysis_results.get("std_peak_currents", {}) or {}
            cov  = self.analysis_results.get("cov_peak_currents", {}) or {}
            keys = sorted(mean.keys())
            if keys:
                sheets["DPV Summary"] = pd.DataFrame([{
                    "Key": k,
                    "Mean Peak Current": mean.get(k, ""),
                    "Standard Deviation": std.get(k, ""),
                    "Coefficient of Variation": cov.get(k, ""),
                } for k in keys])

        # ---------- write Excel ----------
        try:
            with pd.ExcelWriter(save_path, engine="openpyxl") as writer:
                for sheet_name, df in sheets.items():
                    df.to_excel(writer, sheet_name=sheet_name, index=False)
        except ModuleNotFoundError:
            messagebox.showerror(
                "Save Failed",
                "Excel export requires openpyxl.\n\nRun:\n  pip install openpyxl"
            )
            return
        except Exception as e:
            messagebox.showerror("Save Failed", f"Could not save Excel file:\n{e}")
            return

        messagebox.showinfo("Results Saved", f"Saved:\n{save_path}")

        # ---------- move plots if present ----------
        if isinstance(self.analysis_results, dict) and "plot_filenames" in self.analysis_results:
            try:
                base = os.path.splitext(file_name)[0]
                for key, plot_files in self.analysis_results["plot_filenames"].items():
                    if isinstance(plot_files, list):
                        for i, plot_file in enumerate(plot_files):
                            plot_save_path = os.path.join(save_directory, f"{base}_{key}_{i+1}.png")
                            os.rename(plot_file, plot_save_path)
                    else:
                        plot_save_path = os.path.join(save_directory, f"{base}_{key}.png")
                        os.rename(plot_files, plot_save_path)
            except Exception as e:
                messagebox.showwarning("Plot Save Warning", f"Saved results, but plot moving failed:\n{e}")



    def load_blank_responses(self, filepath):
        # Placeholder: Load blank responses from file (implement as needed)
        # Here we assume it loads a list or array of blank responses
        # For example, assuming the file is a CSV with one column of blank responses
        return np.loadtxt(filepath, delimiter=',')  # Example placeholder

    def open_plot_selection_window(self, analysis_option, headers, data_array):
        plot_selection_window = Toplevel(self.master)
        plot_selection_window.title("Select Plots")
        plot_selection_window.geometry("350x500+{}+{}".format(self.master.winfo_x() - 350, self.master.winfo_y()))

        tk.Label(plot_selection_window, text="Select the plots you want to display:").pack(anchor='w')

        checkbox_frame = tk.Frame(plot_selection_window)
        checkbox_frame.pack(fill='both', expand=True)

        self.plot_vars = []
        num_plots = len(range(0, len(headers), 2))

        # Initialize select_all_var and ensure it's set to 1 (checked) by default
        self.select_all_var = tk.IntVar(value=1)
        select_all_checkbox = tk.Checkbutton(checkbox_frame, text="Select All", variable=self.select_all_var, command=self.toggle_all)
        select_all_checkbox.grid(row=0, column=0, sticky="w")

        # Set all individual checkboxes to checked by default
        for i in range(num_plots):
            var = tk.IntVar(value=1)  # Initialize as checked
            self.plot_vars.append(var)
            checkbox = tk.Checkbutton(checkbox_frame, text=f'Plot {i+1}', variable=var)
            checkbox.grid(row=i % 15 + 1, column=i // 15, sticky="w", padx=5)

        tk.Button(plot_selection_window, text="Plot Selected", command=lambda: self.plot_selected(analysis_option)).pack(pady=10)

    def toggle_all(self):
        # Check if select_all_var is checked
        if self.select_all_var.get() == 1:
            # Check all plot checkboxes
            for var in self.plot_vars:
                var.set(1)
        else:
            # Uncheck all plot checkboxes
            for var in self.plot_vars:
                var.set(0)

    def display_results(self, results):
        """
        Summarise each distinguishable peak (Peak # 1, 2, …) for every
        (Analyte, Concentration) pair across replicates.

        Columns:
            Analyte | Conc. | Peak # | Peak Max (µA) | Peak Pos (V) |
            FWHM (V) | σ (µA) | RSD %
        """

        if not results or 'results' not in results:
            messagebox.showinfo("No data", "Nothing to show.")
            return

        # ────────── helper: aggregate replicate data by peak rank ────────────
        # Build { (conc, analyte) : [ [peak1 dict, peak2 …]  ← replicate A,
        #                             [peak1 dict, …]        ← replicate B, … ] }
        grouped = defaultdict(list)
        for rec in results['results']:
            key = (rec['Concentration'], rec['Analytes'])
            grouped[key].append(rec)

        # We need the replicate structure (rows grouped by Entry) so we re-nest:
        per_entry = defaultdict(lambda: defaultdict(list))
        for rec in results['results']:
            key = (rec['Concentration'], rec['Analytes'])
            per_entry[key][rec['Entry']].append(rec)

        # Sort each replicate’s peaks left→right (ascending voltage)
        for key in per_entry:
            for entry in per_entry[key]:
                per_entry[key][entry].sort(key=lambda r: r['Peak Voltage'])

        # ────────── build rows for the table ─────────────────────────────────
        rows = []   # each is (Analyte, Conc, idx, mean_amp, mean_pos, mean_w, σ, RSD)
        for key, entry_dict in per_entry.items():
            conc, analyte = key
            replicates = list(entry_dict.values())
            max_peaks = max(len(lst) for lst in replicates)

            for idx in range(max_peaks):        # Peak # idx+1
                amps  = [lst[idx]['Adjusted Peak Current']
                        for lst in replicates if idx < len(lst)]
                volts = [lst[idx]['Peak Voltage']
                        for lst in replicates if idx < len(lst)]
                widths = [lst[idx]['FWHM'] for lst in replicates
                        if idx < len(lst) and lst[idx]['FWHM'] is not None]

                if not amps:          # no data for this rank in any replicate
                    continue

                mean_amp = np.mean(amps)
                std_amp  = np.std (amps, ddof=0)
                rsd_amp  = 100 * std_amp / mean_amp if mean_amp else np.nan

                mean_pos = np.mean(volts)
                mean_w   = np.mean(widths) if widths else np.nan

                rows.append((
                    analyte, conc, idx+1,
                    mean_amp, mean_pos, mean_w,
                    std_amp, rsd_amp
                ))

        # ────────── Tk window & Treeview set-up ──────────────────────────────
        win = tk.Toplevel(self.master)
        win.title("DPV Peak Summary")

        frame = ttk.Frame(win, padding=6)
        frame.pack(fill="both", expand=True)

        cols = ("analyte", "conc", "peak",
                "max", "pos", "fwhm", "std", "rsd")
        hdr = {
            "analyte": "Analyte",
            "conc"   : "Conc.",
            "peak"   : "Peak #",
            "max"    : "Peak Max (µA)",
            "pos"    : "Peak Pos (V)",
            "fwhm"   : "FWHM (V)",
            "std"    : "σ (µA)",
            "rsd"    : "RSD (%)",
        }

        tree = ttk.Treeview(frame, columns=cols, show="headings", height=14)
        for c in cols:
            tree.heading(c, text=hdr[c])
            w = 120 if c in ("max", "pos", "fwhm", "std", "rsd") else 90
            tree.column(c, anchor="center", width=w)

        vsb = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        hsb = ttk.Scrollbar(frame, orient="horizontal", command=tree.xview)
        tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)

        tree.grid(row=0, column=0, sticky="nsew")
        vsb.grid(row=0, column=1, sticky="ns")
        hsb.grid(row=1, column=0, sticky="ew")

        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)

        # ────────── insert rows ──────────────────────────────────────────────
        fmt = lambda x, digits=5: ("—" if x is None or np.isnan(x)
                                else f"{x:.{digits}g}")
        for a, c, p, m, v, w, s, r in rows:
            tree.insert(
                "", "end",
                values=(a, c, p,
                        fmt(m, 5), fmt(v, 5), fmt(w, 5),
                        fmt(s, 5), fmt(r, 4))
            )



    def display_lod_results(self, results):
        # Display the LOD results in a new window or a suitable UI component
        result_window = Toplevel(self.master)
        result_window.title("LOD Analysis Results")
        
        text_area = tk.Text(result_window, wrap=tk.WORD, width=80, height=20)
        text_area.pack(padx=10, pady=10)

        lod_results = results.get('lod_results', {})
        result_text = "LOD Analysis Results\n\n"

        for key, value in lod_results.items():
            result_text += f"{key}: {value}\n"
        
        text_area.insert(tk.END, result_text)

    def display_t_test_results(self, results):
        # Display the t-test results in a new window or a suitable UI component
        result_window = Toplevel(self.master)
        result_window.title("T-test Analysis Results")
        
        text_area = tk.Text(result_window, wrap=tk.WORD, width=80, height=20)
        text_area.pack(padx=10, pady=10)

        t_test_results = results.get('t_test_results', [])
        result_text = "T-test Analysis Results\n\n"

        if isinstance(t_test_results, list):
            for i, result in enumerate(t_test_results, 1):
                result_text += f"Test {i}: {result}\n"
        else:
            result_text += "No t-test results found."

        text_area.insert(tk.END, result_text)

    def plot_selected(self, analysis_option):
        self.last_analysis_option = analysis_option
        self.peak_regions = self._parse_peak_region_string(self.peak_entry.get())
        selected_indices = [i * 2 for i, var in enumerate(self.plot_vars) if var.get()]
        print(f"Selected plots for {analysis_option}: {selected_indices}")

        if (analysis_option == "Plot Data Array with Corrected Baseline"
                and self.peak_regions):                 # user entered at least one window
            all_regions = self.peak_regions.copy()      # keep full dict for later restore

            for key in all_regions:                     # e.g. 'HX', then 'UA', …
                print(f"→ plotting only '{key}' window")
                self.peak_regions = {key: all_regions[key]}   # TEMP: 1-key dict
                # call the usual single-plot helper – it now sees only that window
                self.display_and_save_plot(
                    self.plot_data_array_with_corrected_baseline,
                    selected_indices                       # keep user’s curve selection
                )

            self.peak_regions = all_regions              # restore original dict
            return                                       # done – skip generic section

        if analysis_option == "Plot Data Array":
            self.display_and_save_plot(self.plot_data_array, selected_indices)
        elif analysis_option == "Plot Data Array with Corrected Baseline":
            self.display_and_save_plot(self.plot_data_array_with_corrected_baseline, selected_indices)
        elif analysis_option == "Plot Concentrations vs Mean Peak Currents":
            self.display_and_save_multiple_plots(self.plot_concentrations_vs_mean_peak_currents, selected_indices)
        elif analysis_option == "Analyze Peak Currents":
            self.display_and_save_multiple_plots(
                self.analyze_peak_currents,
                selected_indices,
                self.analysis_results['mean_peak_currents'],
                self.analysis_results['std_peak_currents']
            )
        elif analysis_option == "Observed vs Expected Concentration":
            # Force None so we always plot all peaks
            self.display_and_save_multiple_plots(
                self.plot_observed_vs_expected_concentration,
                None,
                self.analysis_results['mean_peak_currents']
            )
        elif analysis_option == "Peak Deconvolution":
            # calls your new deconvolution routine, passing the user’s curve picks:
            self.perform_peak_deconvolution(self.filepath, selected_indices)
        elif analysis_option == "Generate Peak Report":
            # For the report, store the selected indices and continue
            self.perform_peak_report_analysis(
                self.filepath,
                selected_indices
            )
        elif analysis_option == "Residual vs Potential Plot":
            # call the routine directly (or wrap with display_and_save_plot
            # if you want it auto-saved in the same folder)
            self.plot_residual_vs_peak_location(selected_indices)
        else:
            print(f"Selected plots not handled for: {analysis_option}")

    def display_and_save_plot(self, plot_func, selected_indices):
        temp_dir = tempfile.mkdtemp()
        save_path = os.path.join(temp_dir, "plot.png")
        
        # Call the plot function
        plot_func(self.analysis_results['data_array'], self.analysis_results['headers'], self.analysis_results['parsed_metadata'], save_path, selected_indices)
        
        if isinstance(save_path, str):
            try:
                img = Image.open(save_path)
                img.show()
            except FileNotFoundError as e:
                print(f"File not found: {e}")
        else:
            print(f"Error: save_path is not a string but a {type(save_path)}")

    def display_and_save_multiple_plots(self, plot_func, selected_indices, *args):
        # Create a temporary directory to save the plot images
        temp_dir = tempfile.mkdtemp()

        # Call the plot function to generate and save the plots
        plot_filenames = plot_func(*args, temp_dir, selected_indices)

        # Display each plot
        for plot_file in plot_filenames:
            img = Image.open(plot_file)
            img.show()

    # --------------------------------------------------------------------------
    # 1)  RAW DATA PLOT
    # --------------------------------------------------------------------------
    def plot_data_array(
            self, data_array, headers, parsed_metadata,
            save_path, selected_indices=None):

        import numpy as np
        import matplotlib.pyplot as plt
        plt.figure(figsize=(10, 6))

        if selected_indices is None:
            selected_indices = range(0, len(headers), 2)

        for i in selected_indices:
            potential = data_array[:, i]
            current   = data_array[:, i + 1]

            # drop NaNs ----------------------------------------------------------
            keep = ~np.isnan(potential) & ~np.isnan(current)
            potential = potential[keep]
            current   = current[keep]

            if potential.size == 0:
                print(f"[DBG] SKIP curve {i//2}: empty after NaN filter")
                continue

            # -------- crop to user-defined window(s) ----------------------------
            meta    = parsed_metadata[i // 2]
            analyte = meta.get('Analytes', 'UNK')
            winlist = self._windows_for_analyte(analyte)

            # ----------------- DEBUG (per curve) --------------------------------
            print(f"[DBG] Plot loop curve={i//2:02d} col={i:02d}: analyte={analyte!r}, winlist={winlist}")
            if winlist:
                print(f"      applying {len(winlist)} window(s): {winlist}")
            elif getattr(self, "peak_regions", None):
                print(f"      no window found; peak_regions keys={list(self.peak_regions.keys())}")
            # --------------------------------------------------------------------

            # If regions were given but analyte has no window, plot the full curve
            if getattr(self, "peak_regions", None) and winlist is None:
                print(f"[DBG] curve {i//2}: {analyte} has no defined peak window → plotting full curve.")

            if winlist:
                mask = np.logical_or.reduce(
                    [(potential >= lo) & (potential <= hi) for lo, hi in winlist]
                )
                print(f"      points before={potential.size:4d}  after={int(mask.sum()):4d}")

                potential = potential[mask]
                current   = current[mask]

                if potential.size == 0:
                    print(f"[DBG] SKIP curve {i//2}: no points left after windowing")
                    continue

            label = f"{analyte} – {meta.get('Concentration', '')}"
            plt.plot(potential, current, label=label)

        plt.xlabel('Potential (V)')
        plt.ylabel('Current (µA)')
        plt.title('Overlapping Plots of Potential vs Current')
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
        plt.tight_layout()
        plt.savefig(save_path)
        plt.close()

    # --------------------------------------------------------------------------
    # 2)  BASELINE-CORRECTED PLOT
    # --------------------------------------------------------------------------
    def plot_data_array_with_corrected_baseline(
            self, data_array, headers, parsed_metadata,
            save_path, selected_indices=None):

        import numpy as np
        import matplotlib.pyplot as plt
        from scipy import sparse
        from scipy.sparse.linalg import spsolve

        plt.figure(figsize=(10, 6))

        if selected_indices is None:
            selected_indices = range(0, len(headers), 2)

        def baseline_als(y, lam=1e5, p=0.01, niter=10):
            L = len(y)
            D = sparse.csc_matrix(np.diff(np.eye(L), 2))
            w = np.ones(L)
            for _ in range(niter):
                W = sparse.spdiags(w, 0, L, L)
                z = spsolve(W + lam * D.dot(D.T), w * y)
                w = p * (y > z) + (1 - p) * (y < z)
            return z

        for i in selected_indices:
            V_full = data_array[:, i]
            I_full = data_array[:, i + 1]

            keep = ~np.isnan(V_full) & ~np.isnan(I_full)
            V_full, I_full = V_full[keep], I_full[keep]

            if V_full.size == 0:
                print(f"[DBG] SKIP curve {i//2}: empty after NaN filter")
                continue

            # ➊ baseline on the FULL curve
            baseline = baseline_als(I_full)
            Y_full   = I_full - baseline

            # ➋ optional window AFTER correction
            meta    = parsed_metadata[i // 2]
            analyte = meta.get('Analytes', 'UNK')
            winlist = self._windows_for_analyte(analyte)

            # ----------------- DEBUG (per curve) --------------------------------
            print(f"[DBG] Baseline plot curve={i//2:02d} col={i:02d}: analyte={analyte!r}, winlist={winlist}")
            if winlist:
                print(f"      applying {len(winlist)} window(s): {winlist}")
            elif getattr(self, "peak_regions", None):
                print(f"      no window found; peak_regions keys={list(self.peak_regions.keys())}")
            # --------------------------------------------------------------------

            # default is full curve
            V, Y = V_full, Y_full

            # If regions were given but analyte has no window, plot the full curve
            if getattr(self, "peak_regions", None) and winlist is None:
                print(f"[DBG] curve {i//2}: {analyte} has no defined peak window → plotting full curve.")

            if winlist:
                mask = np.logical_or.reduce([(V_full >= lo) & (V_full <= hi) for lo, hi in winlist])
                print(f"      points before={V_full.size:4d}  after={int(mask.sum()):4d}")

                V, Y = V_full[mask], Y_full[mask]

                if V.size == 0:
                    print(f"[DBG] SKIP curve {i//2}: no points left after windowing")
                    continue

            label = f"{analyte} – {meta.get('Concentration', '')}"
            plt.plot(V, Y, label=label)

        plt.xlabel('Potential (V)')
        plt.ylabel('Current (µA)')
        plt.title('Corrected Plots of Potential vs Current')
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize='small', ncol=2)
        plt.tight_layout()
        plt.savefig(save_path)
        plt.close()
        return save_path


    # --------------------------------------------------------------------------
    # 3)  MEAN PEAK CURRENT PLOT
    # --------------------------------------------------------------------------
    def plot_concentrations_vs_mean_peak_currents(self, mean_peak_currents, base_save_path, selected_indices=None):
        import os
        from collections import defaultdict
        import matplotlib.pyplot as plt

        temp_dir = base_save_path
        plot_filenames = []

        analytes_dict = defaultdict(list)
        for key, mean_list in mean_peak_currents.items():
            conc_str, analytes = key
            try:
                # strip units (supports comma decimals)
                c_val = float(conc_str.replace(',', '.')[:-2])
            except Exception:
                continue
            analytes_dict[analytes].append((c_val, mean_list))

        for analytes, data in analytes_dict.items():
            data.sort(key=lambda x: x[0])
            concentrations, mean_lists = zip(*data)  # mean_lists is list of [peak1, peak2, ...]
            plt.figure(figsize=(10, 6))
            for i, col in enumerate(zip(*mean_lists)):
                if selected_indices is None or i in selected_indices:
                    plt.scatter(concentrations, col, label=f"{analytes} - Peak {i+1}")
            plt.xscale('log')
            plt.xlabel('Concentration (µM)')
            plt.ylabel('Mean Peak Current (µA)')
            plt.title(f'Mean Peak Currents for: {analytes}')
            plt.legend()
            plt.tight_layout()

            save_path = os.path.join(temp_dir, f"{os.path.basename(base_save_path)}_{analytes}.png")
            plt.savefig(save_path); plt.close()
            plot_filenames.append(save_path)

        return plot_filenames


    def analyze_peak_currents(self,
                            mean_peak_currents: dict,
                            std_peak_currents: dict,
                            base_save_path: str,
                            selected_indices=None):

        print("↳  Keys arriving in mean_peak_currents:")
        for k in list(mean_peak_currents)[:10]:
            print("   ", k)
        print("   …")

        def numeric_conc(s: str | None) -> float | None:
            """
            Return the first *decimal* number in the string, ignoring the day part in
            labels such as 'HX_D29_60µM'.
            """
            if not s:
                return None
            # strip a leading 'Dxx_' if present e.g. D29_60µM → 60µM
            s = re.sub(r'^D\d+[._]', '', s, flags=re.I)      # NEW
            s = s.replace(',', '.')                          # allow comma decimals
            m  = re.search(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', s)
            return float(m.group(0)) if m else None


        analytes_dict: dict[str, list] = defaultdict(list)

        for key, mean_pk in mean_peak_currents.items():
            conc_str, analyte = key
            c_val = numeric_conc(conc_str)
            # new guard: ignore 0 or negative concentrations
            if c_val is None or c_val <= 0:
                print(f"⚠  skipped row – invalid conc '{conc_str}' → {c_val}")
                continue

            std_err = std_peak_currents.get(key, [0] * len(mean_pk))
            analytes_dict[analyte].append((c_val, mean_pk, std_err))

        # ---- 3) fit & plot -----------------------------------------------
        calib_models = {}
        plot_filenames = []
        temp_dir = base_save_path                    # folder that came in

        for analyte, rows in analytes_dict.items():
            # make sure we have data
            rows.sort(key=lambda x: x[0])            # sort by concentration
            if not rows:
                continue

            concentrations, mean_pk_list, std_list = zip(*rows)
            plt.figure(figsize=(10, 6))

            for i, mean_pk in enumerate(zip(*mean_pk_list)):
                if selected_indices is not None and i not in selected_indices:
                    continue            # user did not select this peak

                if len(concentrations) < 2:
                    print(f"⚠  not enough points to fit {analyte} – peak {i+1}")
                    continue

                # optional error bars
                errors = [s[i] for s in std_list] if std_list else None
                if errors:
                    plt.errorbar(concentrations, mean_pk, yerr=errors,
                                fmt='o', label=f"{analyte} – Peak {i+1}")
                else:
                    plt.scatter(concentrations, mean_pk,
                                label=f"{analyte} – Peak {i+1}")

                # ----- fit log10(C) vs current ----------------------------
                log_c = np.log10(concentrations)
                slope, intercept, r2, *_ = linregress(log_c, mean_pk)
                calib_models[(analyte, i)] = (slope, intercept)   # ❹ store fit
                plt.plot(concentrations, slope*log_c + intercept,
                        label=(f"Fit Peak {i+1} "
                                f"(R²={r2**2:.2f}, m={slope:.2f}, b={intercept:.2f})"))

            plt.xscale('log')
            plt.xlabel('Concentration (µM)')
            plt.ylabel('Mean Peak Current (µA)')
            plt.title(f'Mean Peak Currents – {analyte}')
            plt.legend()
            plt.tight_layout()

            img_path = os.path.join(temp_dir, f"{base_save_path}_{analyte}.png")
            plt.savefig(img_path)
            plt.close()
            plot_filenames.append(img_path)

        # ---- 4) hand the fits to the rest of the app ---------------------
        self._cal_models = calib_models
        return plot_filenames

    def plot_observed_vs_expected_concentration(self, mean_peak_currents, base_save_path, selected_indices=None):
        """
        Plots observed concentration vs. expected concentration for each analyte.
        Adds R² to the legend labels.
        """
        plot_filenames = []
        analytes_dict = defaultdict(list)

        # Group data by analytes
        for key, mean_peaks in mean_peak_currents.items():
            concentration_str, analytes = key
            try:
                c_val = float(concentration_str[:-2])  # e.g. "50uM" -> 50.0
            except ValueError:
                continue
            # Each entry: (concentration_value, [peak1, peak2, ...])
            analytes_dict[analytes].append((c_val, mean_peaks))

        for analytes, data in analytes_dict.items():
            data.sort(key=lambda x: x[0])  # Sort by ascending concentration
            max_peaks = max(len(peaks) for (_, peaks) in data)

            plt.figure(figsize=(10, 6))

            for peak_idx in range(max_peaks):
                # Gather x_vals (expected) and y_vals (peak current) for this peak index
                x_vals, y_vals = [], []
                for (conc, peaks) in data:
                    if peak_idx < len(peaks):
                        x_vals.append(conc)
                        y_vals.append(peaks[peak_idx])

                # Must have at least 2 data points to do regression
                if len(x_vals) < 2:
                    continue

                # Fit: i = m*C + b
                slope, intercept, r_val, p_val, std_err = linregress(x_vals, y_vals)
                # Observed concentration
                c_obs = [(y - intercept) / slope for y in y_vals]

                # Include R² in label
                label_str = (
                    f"{analytes} - Peak {peak_idx+1}\n"
                    f"R²={r_val**2:.3f}, N={len(x_vals)}"
                )
                plt.scatter(x_vals, c_obs, label=label_str)

            # Identity line
            all_concs = [c for (c, peaks) in data]
            if all_concs:
                min_val, max_val = min(all_concs), max(all_concs)
                plt.plot([min_val, max_val], [min_val, max_val], 'k--', alpha=0.4)

            plt.xlabel("Expected Concentration (uM)")
            plt.ylabel("Observed Concentration (uM)")
            plt.title(f"Observed vs Expected: {analytes}")
            plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
            plt.tight_layout()

            filename = os.path.join(base_save_path, f"Obs_vs_Exp_{analytes}.png")
            plt.savefig(filename)
            plt.close()

            plot_filenames.append(filename)

        return plot_filenames

    def plot_residual_vs_peak_location(self, selected_indices=None):
        """
        Bland–Altman scatter: residual (µA) vs peak potential (V).
        """
        import numpy as np, matplotlib.pyplot as plt
        from collections import defaultdict
        if not getattr(self, "_cal_models", None) or not self._cal_models:
            tk.messagebox.showwarning(
                "No calibration",
                "Run “Analyze Peak Currents” first (with at least two concentrations per peak)."
            )
            return
        # filter curves if user pre-selected some
        chosen_entries = None
        if selected_indices is not None:
            chosen_entries = {i // 2 for i in selected_indices}

        # group residuals per (Analyte, peak#) so we can colour-code
        data = defaultdict(list)   #  {(analyte, k): [(V,res), …]}

        for row in self.analysis_results['results']:
            if chosen_entries and row['Entry'] not in chosen_entries:
                continue

            analyte = row['Analytes']
            conc    = row['Concentration']
            peak_V  = row['Peak Voltage']
            Iobs    = row['Adjusted Peak Current']

            # Determine which peak number this is within its Entry
            k = sum(r['Entry']==row['Entry'] and r['Peak Voltage']<peak_V
                    for r in self.analysis_results['results']
                    if r['Analytes']==analyte)      # 0 for 1st peak, 1 for 2nd …

            model_key = (analyte, k)
            if model_key not in self._cal_models:
                # calibration not available (e.g. peak outside fit); skip
                continue

            slope, intercept = self._cal_models[model_key]

            # need the concentration in *numeric* form for prediction
            import re
            #c_val = float(re.match(r"([0-9]*\.?[0-9]+)", conc).group(1))
            match = re.match(r"([0-9]*\.?[0-9]+)", conc)
            if not match:
                continue                           # weird label → skip
            c_val = float(match.group(1))
            if c_val <= 0:
                continue                           # cannot take log10(0) → skip
            Ipred = slope * np.log10(c_val) + intercept
            resid = Iobs - Ipred
            data[model_key].append((peak_V, resid))

        # ── draw ──────────────────────────────────────────────────────────────
        plt.figure(figsize=(7,5))
        for (analyte, k), pts in data.items():
            V, R = zip(*pts)
            lbl  = f"{analyte} – Peak {k+1}"
            plt.scatter(V, R, label=lbl, alpha=0.8)

        plt.axhline(0, color='k', lw=0.8, ls='--')
        plt.xlabel("Peak potential  /  V")
        plt.ylabel("Residual (Iₒᵦₛ – I_fitted)  /  µA")
        plt.title("Residual vs Peak Potential")
        plt.legend(bbox_to_anchor=(1.04,1), loc='upper left', fontsize='small')
        plt.tight_layout()
        plt.show()


#_____________________________
# Create Main Application
#_____________________________

from tkinter import font

# Main Application Window (For completeness)
class MainApp:
    def __init__(self, master):
        self.master = master
        master.title("Electrochemical Analysis Software Interface (EASI)")
        master.geometry("620x340")

        headline_font = tk.font.Font(family="Helvetica", size=18, weight="bold")

        self.header_frame = tk.Frame(master)
        self.header_frame.grid(row=0, column=0, columnspan=2, padx=20, pady=10, sticky="w")

        self.headline = Label(self.header_frame, text="EASI", font=headline_font)
        self.headline.pack(side="right")

#        logo_path = r"C:\Users\Jonat\Desktop\Electrochemical Analysis Software Interface(EASI)\LOGO.gif"
#        self.logo_image = tk.PhotoImage(file=logo_path)
#        self.logo_image = self.logo_image.subsample(15, 15)
#        self.logo_label = Label(self.header_frame, image=self.logo_image)
#        self.logo_label.pack(side="left", padx=10)

        self.content_frame = tk.Frame(master)
        self.content_frame.grid(row=1, column=0, columnspan=2, sticky="nw")

        self.description = Label(self.content_frame, text="Welcome to the Electrochemical Analysis Software Interface (EASI).\n"
                                                          "This tool provides various electrochemical analysis methods:\n"
                                                          "1. Cyclic Voltammetry(CV) Analysis\n"
                                                          "2. Differential Pulse Voltammetry(DPV) Analysis\n"
                                                          "3. Electrochemical Impedance Spectroscopy(EIS) Analysis\n"
                                                          "4. Customised Plotting Analysis\n"
                                                          "5. Reference-based Mixture Analysis\n"
                                                          "\n"
                                                          "Please select an option on the right to proceed.",
                                 justify="left", padx=10, pady=10)
        self.description.grid(row=0, column=0, sticky="nw")

        self.button_frame = tk.Frame(self.content_frame)
        self.button_frame.grid(row=0, column=1, padx=10, pady=10, sticky="ne")

        self.open_cv_button = Button(self.button_frame, text=" Open CV Analysis ", command=self.open_cv)
        self.open_cv_button.grid(row=0, column=0, pady=5)

        self.open_dpv_button = Button(self.button_frame, text="Open DPV Analysis", command=lambda: self.open_dpv(master))
        self.open_dpv_button.grid(row=1, column=0, pady=5)

        self.open_eis_button = Button(self.button_frame, text=" Open EIS Analysis ", command=self.open_eis)
        self.open_eis_button.grid(row=2, column=0, pady=5)

        self.open_plot_button = Button(self.button_frame, text="  Custom Plotting  ", command=self.open_plot)
        self.open_plot_button.grid(row=3, column=0, pady=5)

        self.open_mixture_button = Button(self.button_frame, text="Mixture Analysis", command=self.open_mixture)
        self.open_mixture_button.grid(row=4, column=0, pady=5)

    def open_cv(self):
        new_window = Toplevel(self.master)
        CVApp(new_window)

    def open_dpv(self, master):
        new_window = Toplevel(master)
        DPVApp(new_window, master)

    def open_eis(self):
        new_window = Toplevel(self.master)
        EISApp(new_window)

    def open_plot(self):
        new_window = Toplevel(self.master)
        Custom_Plot_App(new_window)

    def open_mixture(self):
        new_window = Toplevel(self.master)
        MixtureAnalysisApp(new_window)

if __name__ == "__main__":
    root = tk.Tk()
    main_app = MainApp(root)
    root.mainloop()
