# Troubleshooting EASI

[Home](../README.md) · [Setup](GETTING_STARTED.md) · [User guide](USER_GUIDE.md)

## Start with the correct shell and interpreter

### PowerShell reports “Unexpected token '\\'”

A prompt beginning with `PS` is PowerShell. A trailing `\` from a Bash command does not belong there.

From the checkout, use one line:

```powershell
.\.venv\Scripts\python.exe .\run_easi.py
```

For a quoted executable path, include the call operator:

```powershell
& "C:\path to Python\python.exe" "C:\path to EASI\run_easi.py"
```

### A quoted path prints as text

In PowerShell, quoting creates a string. `&` executes the quoted program. The script path must be an argument on the same command line.

### Python or py is not found

Use a supported installed Python executable or Anaconda Prompt. If Python 3.12 is available through the Windows launcher, use `py -3.12`. If you already have a compatible Anaconda environment, see [that setup route](GETTING_STARTED.md#use-an-existing-anaconda-environment).

### ModuleNotFoundError

Install into the same environment you use to launch:

```powershell
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe -m pip check
.\.venv\Scripts\python.exe .\run_easi.py
```

A plain `pip` command may refer to another environment. The original cloned `EASIenv` directory is not a portable installation.

### No tkinter / no display / TclError

The desktop needs Tk support and a graphical display. Test the chosen interpreter with `python -m tkinter`.

On Ubuntu, the system Python usually needs `python3-tk`. In WSL, you can instead launch the working Windows Python as shown in the [WSL guide](GETTING_STARTED.md#from-wsl-open-the-windows-desktop-app). Headless servers can run numerical tests/examples but cannot display the desktop window.

### A plot appears but the app seems to wait

Some legacy Matplotlib windows block until closed. Inspect and close the plot window; the success/save controls may then become available. Mixture Analysis embeds its plot in the results tab.

## Import problems

| Symptom | Check |
| --- | --- |
| No CV data after scan selection | The third table column is treated as scan number; the GUI selects scan 1 |
| First CV data point is skipped | CSV/Excel GUI input expects a header row; the Python API can set `values_row_start=1` for already parsed data |
| EIS column error | The GUI expects real/imaginary impedance in columns 3/4; use the Python API for a different layout |
| Legacy DPV UTF-16/metadata error | Use the instrument export/session format expected by that importer; ordinary two-column CSV belongs in Mixture Analysis |
| Excel file fails in legacy DPV | Prefer `.xlsx`; that path uses openpyxl |
| Old `.xls` fails elsewhere | Install the desktop dependencies, including xlrd |
| Empty or unexpected peak results | Check metadata, units, selected curve and fitting interval; re-import after changing legacy DPV regions |
| File looks correct but signal is wrong | Verify current/potential units; different modes do not share the same conversion rules |
| A session has several measurements | Select the intended trace instead of assuming the first one is correct |

Keep the instrument's raw file intact while preparing a separate import copy.

## Mixture-specific messages

### “Import a measured blank”

The default background method is **Measured blank**. Import its full potential/current curve, or deliberately choose **Already background corrected** or **Endpoint line (estimate)**.

The legacy DPV blank-response list is not a substitute for this curve.

### “Selected range exceeds shared data coverage”

One reference, the mixture or the selected blank does not cover the requested potential limits. Choose a shared interval or import suitable measurements. EASI deliberately does not extrapolate reference signals.

### “At least eight mixture points”

Too few mixture points remain in the common fitting range. Use a wider covered region or a measurement with adequate sampling.

### “Repeated potentials”

The selected file contains duplicate potential coordinates, often from concatenated scans. Select one DPV sweep/curve rather than merging cycles into a single reference.

### “Reference has no signal” or “positive oxidation peaks”

Check units, background subtraction and the fitting interval. This first reference mode is designed for positive oxidation DPV responses, not every possible signed electrochemical signal.

### “Unresolved” despite a close total fit

The reference shapes may be too similar to determine separate contributions. Many different splits can produce the same total response. EASI withholds separate amounts and labels displayed components as one possible split.

A residual close to zero is not proof of correct molecular quantities.

### “Caution” or structured residuals

Check the matching pH, buffer, electrode preparation, pulse settings and chosen background. Interferents, peak shifts or non-additive responses can make the two-reference model inappropriate.

Change conditions based on experimental evidence; do not keep adjusting a fit until the percentages look desirable.

### Concentrations are blank

Enter the concentration of each pure reference if known. Otherwise only signal contributions are requested. Unresolved fits also withhold concentration estimates.

### Signal % differs from the known molar ratio

This is expected when compounds have different response strengths. Apex current share, integrated signal share and molar share are different quantities.

## Calibration and reports

- **Residual vs Potential Plot** needs a preceding **Analyze Peak Currents** run.
- Log-concentration fitting needs positive concentrations and at least two levels.
- The legacy observed/expected and peak-current routines use different fitting conventions; review the model before comparing them.
- The legacy LOD code can use demonstration blank values when no real blanks are supplied. Do not report the result as a validated concentration detection limit.
- Legacy t-tests assume a default sample size of three; check your actual design.
- DPV Save Results does not promise a sheet for every statistic displayed elsewhere.
- Mixture bootstrap intervals exclude reference, blank, electrode and calibration variability.

## Saving

Choose an existing writable output folder and close an Excel workbook before overwriting it. Mixture export creates `.xlsx`, `.png` and `.pdf` files sharing the chosen base name. A partial write error can leave earlier output files present; check the save dialog's error and the actual files.

## Report a reproducible issue

Include the operating system, Python version, Git commit, analysis mode, input format, selected settings and full error message. A minimal synthetic example is preferable to posting unpublished measurements. Describe the expected behaviour separately from the result.
