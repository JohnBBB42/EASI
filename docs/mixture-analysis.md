# Reference mixture analysis

EASI imports electrochemical measurements and helps analyse CV, DPV and EIS data.
The new **Mixture Analysis** window addresses a specific DPV problem: two known
compounds can contribute to one overlapping oxidation peak.

## Try it

1. Restart EASI and click **Mixture Analysis** in the main window.
2. Click **Load synthetic example**, then **Fit Mixture**.
3. Open the results tab to inspect each component, their sum and the residuals.
4. Click **Save workbook and plots** to export an Excel workbook, PNG and PDF.

The example is generated data, not a measurement of 4-OH-PLA or ILA. It contains
30 µM of Compound A and 70 µM of Compound B, using separate 50 µM references.
With the included noise, estimates are approximately 30.1 and 69.9 µM. Different
response strengths mean the signal percentages differ from the 30:70 molar ratio.

## Use experimental measurements

Import a pure A reference, a pure B reference and the mixture. The default names
are 4-OH-PLA and ILA; change them for other known compounds. Match the pH, buffer,
electrode preparation, current units and DPV settings across all measurements.
References from different pH values or pulse settings are not interchangeable.

Choose one background method:

- **Measured blank:** import a matching blank. Its interpolated current is
  subtracted from all three measurements.
- **Already background corrected:** use inputs that have been corrected by the
  same procedure. No further background is removed.
- **Endpoint line (estimate):** fit a straight background to the first and last
  5% of each curve (at least two points per edge) within the fit window. Check
  that these edges do not contain the peaks.

Optionally enter the potential range in volts. Data are fitted only where all
required measurements have coverage; references and blanks are never extrapolated.
At least eight mixture points must remain. Enter measurement conditions in the
notes field so they are retained in the workbook.

Leave reference concentrations blank to report signal contributions only. If
entered, each estimated concentration is the fitted reference scale multiplied
by that reference's concentration. This is a single-reference estimate assuming
linear, additive responses, not a validated multi-level calibration.

## Files and units

- CSV, tab-separated text and Excel (`.xlsx`; legacy `.xls` needs `xlrd`): select the 1-based potential/current column
  numbers before importing. Header and metadata rows are skipped when they are
  not numeric. Comma, semicolon and tab delimiters, decimal commas, UTF-8 and
  UTF-16 are supported. Excel import reads the first sheet.
- PalmSens `.pssession`: select one DPV curve from the session's curve picker.
  Axis arrays, raw arrays and Values/DataSet representations are supported.
- All curves are converted to V and µA. Recognized table headers and PalmSens
  unit types override the selected fallback units. For unlabelled numeric
  files, set the correct units before importing; reload after changing settings.
- Repeated potentials are rejected: select a single DPV sweep rather than a
  concatenation of scans. Non-finite pairs are omitted and descending sweeps
  are sorted before interpolation.

## What is fitted and reported

The program fits the full selected curve with nonnegative least squares:

`corrected mixture = scale_A * corrected reference_A + scale_B * corrected reference_B`

Scales are not constrained to add to one. The fit does not assume Gaussian peak
shapes, force both compounds to be present, change their widths, or infer compound
identity from whether a peak appears on the left or right.

The results include:

- Each compound's current and percentage at the **combined fitted peak maximum**.
- Its integrated signal and percentage over the stated range. Integrated signal
  has units µA V; it is not electrical charge or concentration.
- Optional estimated concentrations, plus conditional 95% uncertainty intervals.
- The measured mixture, both fitted component curves, their sum and residuals.
- An Excel workbook containing **Components**, **Curves** and **Diagnostics**.

## Interpreting reliability

Template similarity is checked using the condition number after each reference
column has unit norm. A condition number of 30 or more withholds separate amounts
and reports **Unresolved**, even when the sum fits perfectly. The plot then shows
one possible split only. No positive fitted mixture signal is also unresolved.

A condition number of 10 or more, or curve error above 10%, reports **Caution**.
Curve error is the residual's Euclidean norm divided by the corrected mixture's
norm. These thresholds are screening heuristics, not experimental acceptance
criteria. **Model checks passed** means only that these checks passed.

Intervals use 200 reproducible residual block-bootstrap draws (seed 42, block
length equal to the integer square root of the number of fitted points, minimum
two). Reference curves are fixed. Intervals exclude reference, electrode, blank
and calibration uncertainty and do not establish detection limits.

Validate the procedure on known mixtures with different ratios and independent
replicates before interpreting unknowns. Check whether known mixtures agree with
the sum of the separate responses. Electrode interactions, interferents, changing
peak shapes or non-additive responses can invalidate this two-reference model.
There has not yet been validation against the thesis's raw measurements.
