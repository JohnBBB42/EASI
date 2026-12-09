# Developer guide

[Home](../README.md) · [Startup](GETTING_STARTED.md) · [User guide](USER_GUIDE.md)

## Architecture

The desktop UI is Tkinter; numerical work uses NumPy, pandas, SciPy, scikit-learn and lmfit; figures use Matplotlib. The package is installed from the `src` layout.

```text
EASI/
├── run_easi.py                    Source-checkout launcher
├── pyproject.toml                 Package metadata and easi command
├── requirements-desktop.txt       Default desktop dependencies
├── requirements-web.txt           Optional experimental web dependencies
├── requirements.txt               Older full/template environment
├── src/electrochemical_methods/
│   ├── launcher.py                CLI, --demo and --smoke-test
│   ├── EASI.py                    Main window and legacy analysis windows
│   ├── Analysis_CV.py             CV baseline/peak analysis
│   ├── Analysis_DPV.py            Legacy multi-curve DPV analysis
│   ├── Analysis_EIS.py            Semicircle and linear-tail analysis
│   ├── Analysis_Mixture.py        Reference loader, fit, diagnostics and export
│   ├── Mixture_Analysis_App.py    Mixture UI
│   ├── Plotting.py / basics.py    Legacy plotting and file helpers
│   ├── EASI_Plotting.py           Earlier plotting helper collection
│   ├── EASI_Utils.py              Earlier UI/helper collection
│   └── frontend.py               Experimental Streamlit interface
├── easi_analysis/                 Experimental Django app
├── easi_project/                  Django project/settings
├── examples/                     Synthetic example generators and inputs
├── tests/                        Analysis regression checks and old template stubs
└── docs/                         Guides and illustrated examples
```

Files such as `EASI_original.py`, `Old stuff.py` and the machine-specific `EASIenv/` directory are retained legacy material, not the current launch route. Recreate an environment with the setup guide; a committed virtual environment is not portable.

## Install for development

Use an isolated Python 3.11+ environment:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe run_easi.py
```

For the optional developer tools:

```powershell
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
```

The standard regression suite uses unittest and does not require the optional pytest/coverage/documentation stack.

## Tests

From the checkout:

```powershell
.\.venv\Scripts\python.exe -X utf8 -m unittest tests.test_desktop_analysis tests.test_mixture_analysis -v
.\.venv\Scripts\python.exe -m pip check
```

These modules test CV scan/column selection and deferred saving; CV session parsing; EIS sign normalization, semicircle/tail fits and saving; DPV weak-peak/global-window behaviour; mixture recovery and ambiguity; table/session units; and mixture exports.

The headered-CV regression checks that trimming a header does not shift peak indices and that numeric scan labels imported as text are accepted.

The older `tests/test_data.py` is an unfinished MLOps-template stub referencing `MyDataset`; it is not the desktop data API. CI explicitly runs the current analysis modules rather than claiming the entire inherited template suite is functional.

The GitHub workflow installs the desktop package on Windows, Ubuntu and macOS with Python 3.11/3.12. It runs numerical checks with the Agg backend and retains generated synthetic results as Actions artifacts. Matrix coverage is a configured check; inspect each run before claiming a platform passed.

### GUI construction check

With a graphical display:

```powershell
.\.venv\Scripts\python.exe run_easi.py --smoke-test
```

This constructs the main window and all five modes, then closes them. It is not a full click-through or experimental validation.

## Reproduce the synthetic mixture

```powershell
.\.venv\Scripts\python.exe examples/generate_mixture_demo.py
```

By default, the script writes into `output/mixture-demo/`:

- four input CSVs: the two 50 µM references, a blank and the 30/70 µM mixture;
- `expected.json` with the known composition and seed;
- `synthetic-mixture-fit.xlsx`, `.png` and `.pdf`.

To choose a different location:

```powershell
.\.venv\Scripts\python.exe examples/generate_mixture_demo.py --output "C:\path to results\easi-demo"
```

Use the same interpreter to generate documentation assets:

```powershell
.\.venv\Scripts\python.exe examples/build_docs_assets.py
```

The inputs, banner and preview in the documentation are generated examples. Do not mix them with experimental validation results.

## Analysis functions

The GUI has deliberately fixed defaults in several legacy modes. Call the numerical functions to control columns, scans, saving and plotting explicitly.

```python
import pandas as pd
from electrochemical_methods.Analysis_CV import Analysis_CV

df = pd.read_csv("cv.csv")
result = Analysis_CV(
    df,
    values_row_start=1,       # pandas already consumed the header
    potential_column=1,
    current_column=2,
    scan_column=0,
    show_plot=False,
    saving_folder=None,
)
print(result["E_pa"], result["i_pa"])
result["fig"].savefig("cv-result.pdf")
```

For a two-column EIS table:

```python
from electrochemical_methods.Analysis_EIS import Analysis_EIS

result = Analysis_EIS(
    df,
    values_row_start=1,
    real_col=1,
    imag_col=2,
    show_plot=False,
    saving_folder=None,
)
```

### Reference mixture API

```python
from electrochemical_methods.Analysis_Mixture import (
    load_traces, fit_mixture, save_mixture
)

a = load_traces("pure-a.csv")[0]       # pick the intended curve for sessions
b = load_traces("pure-b.csv")[0]
mixture = load_traces("mixture.csv")[0]
blank = load_traces("blank.csv")[0]

result = fit_mixture(
    a, b, mixture, blank,
    names=("4-OH-PLA", "ILA"),
    reference_concentrations=(50, 50),
    concentration_unit="µM",
    background="blank",
    conditions="Record matching pH, buffer, electrode and pulse settings here",
)
print(result.components)
print(result.diagnostics)
save_mixture(result, "mixture-result.xlsx")
```

Do not silently choose trace zero from a multi-curve session in production analysis. Inspect the returned trace labels and select the intended measurement.

A `Trace` stores potential/current in V/µA. Use `load_traces` for header/session conversion; arrays supplied directly to `Trace` are already expected in these units. The fitter interpolates within common coverage only, requires eight mixture points and rejects repeated potentials.

Scales come from nonnegative least squares. The normalized condition number screens reference similarity; a good total fit can still have an ambiguous split. Reference uncertainty is not propagated by the current residual bootstrap. See [the full method](mixture-analysis.md).

## Experimental web interfaces

The desktop application is the supported route for the current mixture workflow. The following interfaces are retained prototypes and use separate code paths; they do not automatically receive the desktop's new mixture mode.

### Django, local development only

Install the optional web dependencies in your development environment:

```powershell
.\.venv\Scripts\python.exe -m pip install -e ".[web]"
.\.venv\Scripts\python.exe manage.py migrate
.\.venv\Scripts\python.exe manage.py runserver 127.0.0.1:8000
```

The URL configuration defines the home page and `/cv/`, `/dpv/`, `/eis/` routes. CV/EIS web views currently produce server-side files/status text rather than the desktop's full plotting and export experience.

The committed Django settings enable debug and contain a development key. The commands above bind locally. Production hosting is outside this setup guide and requires a separate configuration review.

### Streamlit prototype

```powershell
.\.venv\Scripts\python.exe -m streamlit run src/electrochemical_methods/frontend.py
```

This earlier frontend includes placeholder/demo functionality and a different analysis interface. Its presence does not establish feature parity or validated quantification.

Dockerfiles, training/model folders and several empty tests were inherited from the project template. They are not required to run the desktop app.

## Change and release workflow

Keep measurement inputs and generated outputs outside source commits. The default ignore rules cover local measurement folders, `data/raw/`, virtual environments and generated `output/`.

Before publishing:

1. Run the two analysis test modules and `pip check`.
2. Run the GUI smoke check on a desktop.
3. Regenerate and inspect the synthetic example if numerical code changes.
4. Check `git diff --check` and review the staged file list.
5. Keep methodological caveats next to quantitative outputs.
6. Push the branch, inspect the CI results and review its pull request before merging.

Do not force-push over collaborators' work. Record the commit and environment when sharing experimental results.
