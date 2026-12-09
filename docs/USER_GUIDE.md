# EASI user guide

[Home](../README.md) · [Installation](GETTING_STARTED.md) · [Mixture method](mixture-analysis.md) · [Troubleshooting](TROUBLESHOOTING.md)

## Contents

1. [The project in plain language](#the-project-in-plain-language)
2. [Choose a mode](#choose-a-mode)
3. [Prepare your measurements](#prepare-your-measurements)
4. [CV: cyclic voltammetry](#cv-cyclic-voltammetry)
5. [DPV: differential pulse voltammetry](#dpv-differential-pulse-voltammetry)
6. [Mixture Analysis: two known compounds](#mixture-analysis-two-known-compounds)
7. [EIS: electrochemical impedance spectroscopy](#eis-electrochemical-impedance-spectroscopy)
8. [Custom Plotting](#custom-plotting)
9. [Find and interpret exports](#find-and-interpret-exports)
10. [A reproducible measurement workflow](#a-reproducible-measurement-workflow)

## The project in plain language

An electrode is placed in a sample and an instrument measures its electrical response. Changing the voltage or excitation frequency gives a curve. Its peaks and shapes can reveal chemical reactions or properties of the electrode.

EASI takes files already recorded by the instrument and helps you examine those curves, calculate summaries, fit selected models and save results. It does not control the instrument or establish a molecule's identity by itself.

The current overlapping-peak application concerns two known compounds, 4-OH-PLA and ILA. Their responses can merge into one broad DPV peak. Separately measured pure-compound curves provide references against which the mixture can be fitted.

## Choose a mode

| Question | Start here |
| --- | --- |
| Where are oxidation and reduction peaks in a cyclic scan? | **Open CV Analysis** |
| What are the DPV peak positions, heights and repeatability? | **Open DPV Analysis** |
| How can two Gaussian shapes describe an overlapping DPV peak? | DPV → **Peak Deconvolution** |
| How much signal comes from each of two known compounds with measured references? | **Mixture Analysis** |
| How does an impedance semicircle and its tail fit? | **Open EIS Analysis** |
| How can I overlay chosen positive-x columns from several files? | **Custom Plotting** |

Main-window buttons open separate windows. Choose an import, analysis and save workflow inside each one. The new mixture mode has its own import settings and background controls; these are not global settings for all modes.

## Prepare your measurements

### Files are mode-specific

| Mode | Practical input choices | Important layout |
| --- | --- | --- |
| CV | PalmSens session, CSV, Excel | A session curve, or potential/current in columns 1/2 with a header row; optional scan index in column 3 |
| Legacy DPV | PalmSens DPV session, instrument-format UTF-16 CSV, supported Excel export | Curve-pair columns plus electrode/analyte/concentration/method metadata |
| Mixture | PalmSens DPV session, ordinary CSV/TSV/text, Excel | Select potential/current columns; recognized units are converted to V and µA |
| EIS | PalmSens session, headered CSV or Excel | Current GUI expects real and imaginary impedance in columns 3/4 |
| Custom Plotting | CSV, Excel | User-selected columns; CSV is read with semicolon separators |

Column numbers in the interface start at **1**. Import layouts are not interchangeable. An ordinary two-column CSV suitable for Mixture Analysis is not automatically suitable for the legacy multi-curve DPV importer.

### Preserve units and provenance

Keep an original copy of every measurement. Record pH, buffer, concentration, dilution, electrode preparation, instrument settings and replicate identity.

Mixture Analysis performs explicit unit conversion. The older CV/DPV interfaces have separate assumptions: the CV GUI labels potential as V and current as A, and the legacy DPV path expects its instrument/export conventions. Verify the source units before interpreting numbers; do not assume every mode normalizes units the same way.

For mixture work, record a matching blank and each pure compound under the same conditions as the mixture. A change in pH or pulse settings can change both peak position and shape.

## CV: cyclic voltammetry

**Purpose:** find oxidation/reduction peak potentials and their baseline-corrected currents in one cyclic scan.

### Run it

1. Click **Open CV Analysis**.
2. Click **Import File**.
3. For a session containing multiple curves, choose one and click **Use selected**.
4. Click **Run Analysis**.
5. Inspect the displayed plot. Close the plot window if a later dialog is waiting.
6. Click **Save Results**, select a directory and enter a base filename.

### Table layout and defaults

The CSV/Excel GUI path reads a header row, then uses potential in column 1 and current in column 2. If a third column exists, it is treated as scan number and **scan 1** is selected. Extra descriptive columns should not occupy that position.

The session path uses its selected parsed curve without the table header skip. No parameter editor is currently exposed for the GUI's scan/column defaults. The Python function offers explicit controls; see [the developer guide](DEVELOPMENT.md#analysis-functions).

### What the results mean

| Field | Meaning |
| --- | --- |
| `E_pa` | Potential at the oxidation/current maximum |
| `E_pc` | Potential at the reduction/current minimum |
| `i_pa`, `i_pc` | Peak current relative to the fitted baseline |
| `Delta_E` | Absolute difference between the two peak potentials |

The plot includes the data, baseline estimates and peak-height arrows. The baseline routine is a practical approximation; examine its placement before using peak currents quantitatively.

**Exports:** `<name>_CV_plot.pdf` and `<name>_CV_results.csv`.

## DPV: differential pulse voltammetry

**Purpose:** examine pulse-voltammetric peaks, summarise replicates and build exploratory analysis plots.

### Import and metadata

1. Click **Open DPV Analysis**.
2. Review **Metadata Fields**. The default order is `Electrode,Analytes,Concentration,Method`.
3. If needed, enter peak regions **before importing**.
4. Click **Import File** and select a supported session/export.
5. Choose the desired analysis from the dropdown and click **Run Analysis**.

Importing computes the base peak results. After changing regions or metadata, re-import to ensure the summary and later analyses all use the same settings. Some plotting operations reread the range field, but that alone does not guarantee every previously computed table has been rebuilt.

The legacy CSV path expects an instrument-style UTF-16 export with metadata and paired V/current columns. Excel support expects a curve-title row, then a V/current header row, followed by numeric rows. Use `.xlsx` for this path; the current legacy DPV Excel importer uses openpyxl even though its dialog also lists `.xls`.

### Peak region examples

```text
0.30-0.50
ALL:0.30-0.50
4-OH-PLA:0.30-0.40; ILA:0.36-0.49
```

A bare interval applies globally. `ALL`, `GLOBAL` and `*` are global keys; a global key takes priority over compound-specific regions. Multiple intervals for one compound can be separated by commas. These examples use positive potentials.

Choose regions that include the relevant peaks and sufficient surrounding signal. A narrow or empty region can remove the feature you intended to analyse.

### What each dropdown option does

| Option | Role and prerequisites |
| --- | --- |
| **DPV analysis** | Displays the imported peak summary: positions, adjusted heights, widths and repeatability statistics |
| **Plot Data Array with Corrected Baseline** | Plots corrected curves; choose which measurements to show |
| **Analyze Peak Currents** | Builds calibration-style plots with replicate error bars; the current routine fits current against `log10(concentration)`, so positive concentrations and at least two concentration levels are needed |
| **Observed vs Expected Concentration** | A legacy comparison plot; its routine uses a different, linear concentration fit, so verify the chosen calibration convention before comparing it with the log-concentration analysis |
| **LOD Analysis** | Displays a legacy limit-of-detection calculation; use real blank responses and review the formula before quantitative use |
| **T-test Analysis** | Displays pairwise comparisons; the current legacy calculation defaults to three observations per group |
| **Generate Peak Report** | Makes a formatted report for selected curves; the save dialog offers PDF/PNG |
| **Peak Deconvolution** | Fits an offset plus two constrained Gaussian components in selected curves |
| **Residual vs Potential Plot** | Plots current residuals against peak potential; run **Analyze Peak Currents** first to create calibration models |

Peak summaries align peaks by their order within curves. A peak number is not automatically a chemical identity.

### Baseline, peak finding and Gaussian deconvolution

The legacy DPV path smooths the signal and uses an asymmetric least-squares baseline. Its fallback peak logic can select the maximum adjusted signal when normal peak detection finds none. Check very weak signals rather than treating every reported maximum as a confirmed analyte peak.

**Peak Deconvolution** fits two mathematical Gaussian shapes. It reports centre, amplitude and width. Its width parameter is Gaussian sigma; FWHM is approximately `2.355 × sigma`. The two fitted components do not establish which molecule produced each one.

Use **Mixture Analysis** when measured pure-compound references are available and you need named molecular contributions.

### Blanks, LOD and t-tests

The DPV **Import Blank Responses File** button is for a list of blank response values used by the legacy LOD calculation. It is not the same input as Mixture Analysis's full potential/current blank curve.

The legacy LOD code substitutes demonstration blank values when no blank responses are supplied. It also uses a slope fitted against log-concentration. Its displayed value must not be interpreted automatically as a validated concentration detection limit. Review the statistical model and use experimental blanks.

The t-test implementation uses pooled variability and a default sample size of three. It is exploratory unless those assumptions match your experiment. It does not replace a study-specific statistical analysis.

### Saving

Click **Save Results**, choose a directory and enter a base filename. The current workbook contains **Info**, **DPV Summary** where available, and **Deconvolution** when that method produced stored results. It does not automatically export every displayed statistic into a separate worksheet. Existing generated plots may also be moved into the chosen directory.

## Mixture Analysis: two known compounds

**Purpose:** estimate each compound's contribution to an overlapping positive oxidation DPV response using its measured reference shape.

### First try the synthetic example

From the main window choose **Mixture Analysis → Load synthetic example → Fit Mixture**.

The example uses references recorded at a simulated 50 µM each and a mixture containing 30 µM A + 70 µM B. It intentionally gives the compounds different response strengths. Expected estimates are about 30.1 and 69.9 µM after the fixed simulated noise.

### Analyse your own mixture

1. Import **Pure compound A**, **Pure compound B** and **Mixture**. Select one curve if a session contains several.
2. Enter the compound names. Their identities follow the references, not left/right peak order.
3. Choose the background method. Import a matching blank for **Measured blank**.
4. Optionally enter each reference concentration and the shared concentration unit. Leave these fields blank for signal contributions only.
5. Optionally restrict the potential range in V. All required curves must cover it.
6. Enter conditions/notes and click **Fit Mixture**.
7. Inspect contributions, the combined fitted curve and the residual plot.
8. Save the workbook and matching PNG/PDF.

For tables, set potential/current columns and fallback units **before opening the file**. Recognized headers or session unit types override these defaults. Reload a file after changing its import settings. A session picker allows selection of one DPV trace; this first version does not automatically pool reference replicates.

### Background choices

| Choice | What happens |
| --- | --- |
| **Measured blank** | A matching blank curve is interpolated and subtracted from all three inputs |
| **Already background corrected** | No additional baseline is removed |
| **Endpoint line (estimate)** | A line is fitted to the beginning/end of each selected curve; check that those edges are outside the peaks |

At least eight mixture points must remain in the common range. Repeated potentials are rejected: select a single DPV sweep rather than concatenated scans. No reference or blank extrapolation is used.

### Reading contributions and reliability

- **At fitted apex:** current from each reference component at the maximum of the combined fitted curve.
- **Apex %:** each component's fraction of the fitted signal at that potential.
- **Area %:** each component's fraction of the integrated signal over the stated range.
- **Reference scale:** multiplier applied to that pure-compound reference. Scales do not have to add to one.
- **Estimated concentration:** scale multiplied by its reference concentration, conditional on linear, additive response.

Integrated signal has units **µA V**, not electrical charge. Signal percentages are not mole percentages.

| Status | Interpretation |
| --- | --- |
| **Model checks passed** | The implemented similarity/error screens passed; experimental validation is still required |
| **Caution** | Reference similarity or curve mismatch makes the split less reliable |
| **Unresolved** | Separate quantities are withheld; plotted components are only one possible split |

The model reports Unresolved for a normalized reference condition number of 30 or more, or no positive fitted mixture signal. A condition number of 10 or more, or relative curve error above 10%, triggers Caution. These are screening heuristics.

Intervals use residual block bootstrap with the references treated as fixed. They exclude reference, blank, electrode and calibration uncertainty. Validate on independent known mixtures, including unequal ratios, before interpreting unknowns.

Read the [detailed method](mixture-analysis.md) for formulas, exact assumptions and the workbook schema.

## EIS: electrochemical impedance spectroscopy

**Purpose:** examine a Nyquist response with a semicircle and an optional linear tail.

1. Click **Open EIS Analysis** and **Import File**.
2. For a session with multiple datasets, select the desired one.
3. Click **Run Analysis**, inspect the fitted plot, then **Save Results**.

The current CSV/Excel GUI path reads a header row and expects real impedance in **column 3** and imaginary impedance in **column 4**, in ohms. The session parser prepares this layout internally. A plain two-column table needs to be reformatted or passed to the Python function with explicit column arguments.

The fitting function sorts by real impedance and flips a predominantly negative imaginary axis to display `-Im(Z)` positive. It fits a semicircle to the early region and attempts a line fit to the tail.

| Output | Meaning |
| --- | --- |
| Left/right intercept | Estimated intersections of the fitted semicircle with the real axis |
| Centre and radius | Geometric parameters of the fitted semicircle |
| Diameter | Twice the radius; its interpretation as charge-transfer resistance depends on the electrochemical model |
| Linear slope/intercept/R² | Tail-fit parameters when a suitable tail is detected |

The plot overlays measured data and the fitted parts. This is a geometric semicircle/tail model, not a general equivalent-circuit fitting package.

**Exports:** `<name>_EIS_plot.pdf` and `<name>_EIS_results.csv`.

## Custom Plotting

**Purpose:** overlay selected columns from several files with custom labels.

1. Choose **Custom Plotting**.
2. Set `values_row_start`, `x_column` and `y_column`.
3. Optionally enter both start/end limits for each axis.
4. Enter the x/y labels and plot title.
5. Click **Run!**, select the files and choose the saving folder.

The row/column controls are 1-based. The current helper reads CSV using **semicolon** separators and uses a **logarithmic x-axis**; x values must therefore be positive. Excel is also supported.

Use EIS mode for a fitted Nyquist plot rather than using this logarithmic overlay as if it were the same representation. The output is a PDF whose name combines your plot title and an imported filename.

## Find and interpret exports

| Workflow | Saved outputs |
| --- | --- |
| CV | Numeric CSV and plot PDF |
| EIS | Numeric CSV and fit PDF |
| DPV Save Results | Excel summary/deconvolution sheets where applicable; associated plots when available |
| DPV Peak Report | A selected report PDF or PNG |
| Mixture Analysis | Excel workbook, PNG and PDF with the same base filename |
| Command-line synthetic example | Generated input CSVs, expected composition JSON and all mixture exports |

The mixture workbook's **Components** sheet contains estimates and conditional intervals; **Curves** contains the sampled data, component curves, total fit and residuals; **Diagnostics** records conditions, sources, thresholds and methodological notes.

## A reproducible measurement workflow

1. Preserve raw files and keep them separate from exports.
2. Check units, import layout and the selected curve before fitting.
3. Use a matching blank and references measured under matching conditions.
4. Inspect the full curve and choose the fitting region deliberately.
5. Examine residuals and sensitivity to background/window choices.
6. Test known mixtures, including unequal ratios and independent replicates.
7. Save the workbook and plots together with measurement conditions and the software commit.

A visually close fit alone does not demonstrate correct molecular concentrations.
