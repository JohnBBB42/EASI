![EASI: electrochemical analysis, from signals to insight](docs/assets/easi-banner.svg)

# EASI · Electrochemical Analysis Software Interface

**Import measurements. Understand peaks. Separate overlapping responses. Export the evidence.**

EASI is a Python desktop application for analysing electrical measurements from electrodes. It brings cyclic voltammetry, differential pulse voltammetry, impedance fitting and plotting into one graphical interface.

The newest mode addresses a practical question: **when two known molecules produce one overlapping DPV peak, how much signal comes from each?** Import their separately measured reference curves and the mixture to estimate their contributions.

[Get started](docs/GETTING_STARTED.md) · [Complete user guide](docs/USER_GUIDE.md) · [Mixture method](docs/mixture-analysis.md) · [Troubleshooting](docs/TROUBLESHOOTING.md) · [Developer guide](docs/DEVELOPMENT.md)

## Choose your workspace

| Main-window button | Use it for | Main results |
| --- | --- | --- |
| **Open CV Analysis** | Oxidation/reduction peaks in a cyclic voltammogram | Peak potentials, baseline-corrected currents, potential separation, PDF and CSV |
| **Open DPV Analysis** | Peak finding, summaries, calibration plots and exploratory deconvolution | Peak tables, baseline plots, reports and Excel summaries |
| **Open EIS Analysis** | A semicircle and, when detected, a linear tail in impedance data | Nyquist fit, semicircle intercepts, diameter and CSV/PDF |
| **Custom Plotting** | Overlay selected spreadsheet/CSV columns | A labelled PDF plot; the current plotting helper uses a logarithmic x-axis |
| **Mixture Analysis** | Contributions from two known, overlapping positive DPV responses | Component curves, signal percentages, conditional intervals and Excel/PNG/PDF |

## Start on Windows

Use **PowerShell**, Python **3.11 or newer** with Tk support, and Git. The instructions below use Python 3.12.

```powershell
git clone https://github.com/JohnBBB42/EASI.git
Set-Location EASI
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe .\run_easi.py
```

You do not need to activate the virtual environment. The desktop installation includes the scientific packages needed by the app; the older, larger `requirements.txt` is retained for legacy compatibility.

**Next time**, open PowerShell in your checkout and run:

```powershell
.\.venv\Scripts\python.exe .\run_easi.py
```

Already have a working Anaconda environment? See [the existing-environment route](docs/GETTING_STARTED.md#use-an-existing-anaconda-environment).

For [WSL](docs/GETTING_STARTED.md#from-wsl-open-the-windows-desktop-app) and [Linux/macOS](docs/GETTING_STARTED.md#native-linux-or-macos), use the commands for that shell. A PowerShell prompt beginning with `PS` needs PowerShell syntax.

## A two-minute mixture demo

```powershell
.\.venv\Scripts\python.exe .\run_easi.py --demo
```

Or open **Mixture Analysis → Load synthetic example → Fit Mixture**.

The generated mixture contains **30 µM A + 70 µM B**, with separate **50 µM references**. With the example's fixed noise, EASI recovers about **30.1 µM A + 69.9 µM B**. These are synthetic data, not measurements of 4-OH-PLA or ILA.

![Synthetic mixture: measured response, fitted components, their sum and residuals](docs/assets/mixture-demo.png)

Signal percentage and concentration percentage answer different questions. Different response strengths mean a 30:70 concentration ratio need not produce a 30:70 current ratio.

## How reference separation works

```mermaid
flowchart LR
    A["Pure compound A"] --> P["Match units and potential range"]
    B["Pure compound B"] --> P
    M["Measured mixture"] --> P
    K["Matching blank, or corrected inputs"] --> P
    P --> F["Fit nonnegative reference scales"]
    F --> D["Check residuals and reference similarity"]
    D --> R["Contributions and conditional intervals"]
    D --> U["Unresolved when separation is unreliable"]
```

The existing **Peak Deconvolution** option fits two Gaussian shapes. **Mixture Analysis** uses measured pure-compound shapes and preserves their supplied identities, even when peak positions change order. Read the [full method and assumptions](docs/mixture-analysis.md).

## Explore further

- [Installation, launch commands, WSL and updating](docs/GETTING_STARTED.md)
- [Every desktop mode, accepted formats and exported files](docs/USER_GUIDE.md)
- [Mixture backgrounds, percentages, uncertainty and reliability](docs/mixture-analysis.md)
- [Shell errors, missing modules, file parsing and interpretation](docs/TROUBLESHOOTING.md)
- [Architecture, Python API, testing, example generation and web prototypes](docs/DEVELOPMENT.md)

## Scientific scope

The software checks computational behaviour using synthetic signals. Experimental quantification still requires matching conditions, appropriate blanks, calibration and validation with known mixtures. Mixture intervals treat references as fixed and exclude reference, electrode and calibration variability. The legacy DPV LOD and t-test tools have additional assumptions described in the user guide.

Only code, documentation and synthetic examples are included in this update. Raw research measurements remain outside the release.
