# Get EASI running

[Home](../README.md) · [User guide](USER_GUIDE.md) · [Troubleshooting](TROUBLESHOOTING.md)

## Before you start

You need Python 3.11 or newer, its Tk GUI support, and a graphical desktop. Python 3.12 is the example version in this guide. Git is useful for cloning and updates; downloading the repository ZIP is also possible.

EASI runs locally. Its main application is a Tk desktop window. The repository also contains experimental Django and Streamlit interfaces; they are separate from the desktop workflow.

| Your situation | Route |
| --- | --- |
| Windows and a new checkout | PowerShell instructions below |
| A working Anaconda environment named `easi` | Existing-environment route |
| You work in WSL but want the normal Windows window | Launch Windows Python from WSL |
| A Linux/macOS desktop | Native installation |
| A server without a graphical display | Run numerical examples/tests; the desktop window needs a display |

## Windows: clean PowerShell setup

Open **PowerShell**. A prompt starting with `PS C:\...` identifies this shell.

```powershell
git clone https://github.com/JohnBBB42/EASI.git
Set-Location EASI
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe .\run_easi.py
```

Run each line in order. If `py -3.12` is unavailable, install a supported Python with Tk or use an existing compatible `python` to create the environment:

```powershell
python --version
python -m venv .venv
```

The editable install registers the package and installs `requirements-desktop.txt`. It includes NumPy, pandas, SciPy, Matplotlib, scikit-learn, Pillow, openpyxl, lmfit and xlrd. It does not install the older template's PyTorch stack.

This route invokes the environment's Python directly, so it does not depend on PowerShell activation scripts or execution-policy changes.

### Daily launch

From your repository checkout:

```powershell
.\.venv\Scripts\python.exe .\run_easi.py
```

Open the synthetic mixture example immediately:

```powershell
.\.venv\Scripts\python.exe .\run_easi.py --demo
```

Check that all analysis windows can be constructed and then closed:

```powershell
.\.venv\Scripts\python.exe .\run_easi.py --smoke-test
```

The smoke check needs a graphical desktop. For ordinary use, keep the terminal open so you can see errors and diagnostics.

### Quoted paths in PowerShell

If a Python executable path contains spaces, start the command with `&`:

```powershell
& "C:\path to Python\python.exe" "C:\path to EASI\run_easi.py"
```

Replace both example paths. A quoted path by itself is a string in PowerShell. Bash's trailing backslash is not PowerShell line continuation; use the commands as single lines.

## Use an existing Anaconda environment

Open Anaconda PowerShell Prompt or a terminal where `conda` is configured, then switch to your cloned repository:

```powershell
conda activate easi
python --version
python -m pip install -e .
python .\run_easi.py
```

Use a new environment if you want to keep an existing analysis environment unchanged:

```powershell
conda create -n easi-desktop python=3.12
conda activate easi-desktop
python -m pip install -e .
python .\run_easi.py
```

A loose-script copy from an earlier EASI setup can still be started with `python EASI.py` from its folder. The source checkout described here uses `run_easi.py`, or the installed package command below.

## From WSL: open the Windows desktop app

First complete the Windows setup. Keep that checkout on a Windows drive so its Windows virtual environment can be used.

In a **WSL/Bash terminal**, navigate to the checkout; replace the example folder:

```bash
cd "/mnt/c/path to/EASI"
./.venv/Scripts/python.exe "$(wslpath -w "$PWD/run_easi.py")"
```

For the mixture demo:

```bash
./.venv/Scripts/python.exe "$(wslpath -w "$PWD/run_easi.py")" --demo
```

This invokes Windows Python and opens a normal Windows GUI. It does not require installing a second Linux copy of EASI. The script argument is converted to a Windows path with `wslpath -w`.

To use an existing Windows Anaconda environment, replace the executable with its WSL-visible path, for example:

```bash
"/mnt/c/Users/YOUR_NAME/anaconda3/envs/easi/python.exe" "$(wslpath -w "$PWD/run_easi.py")"
```

Replace `YOUR_NAME`. These commands belong in WSL/Bash. In PowerShell, use Windows paths and the PowerShell commands above.

Microsoft documents [Windows/Linux command interoperability](https://learn.microsoft.com/en-us/windows/wsl/filesystems#run-windows-tools-from-linux).

## Native Linux or macOS

Use a Python 3.11+ installation with Tk and a graphical display:

```bash
git clone https://github.com/JohnBBB42/EASI.git
cd EASI
python3 -m venv .venv
.venv/bin/python -m pip install -e .
.venv/bin/python run_easi.py
```

On an Ubuntu installation missing Tk or venv support:

```bash
sudo apt-get update
sudo apt-get install python3-tk python3-venv
```

Check Tk with `python3 -m tkinter`; it should open a small test window. A native WSL installation needs a working graphical display such as WSLg; launching Windows Python is the simpler route when the Windows environment already works.

Python's [virtual-environment documentation](https://docs.python.org/3/library/venv.html) explains isolation and platform-specific environment paths.

## Other launch options

After installing the package into your active environment:

```text
easi
easi --demo
python -m electrochemical_methods.launcher
python -m electrochemical_methods.EASI
```

The `--demo` and `--smoke-test` flags belong to `easi`, `run_easi.py` and `electrochemical_methods.launcher`.

## Update an existing checkout

Close EASI before updating. From a clean checkout of the branch you use:

```powershell
git pull --ff-only
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe .\run_easi.py
```

If Git reports local edits, inspect them with `git status` before updating. The command above does not discard work. Use the same checkout that contains the updated source; a separate loose-script folder does not update automatically when you pull this repository.

## First successful run

You should see five buttons: CV, DPV, EIS, Custom Plotting and Mixture Analysis.

Try **Mixture Analysis → Load synthetic example → Fit Mixture**. The second tab shows two component estimates, the combined fit and residuals. Use **Save workbook and plots** to save an Excel workbook with PNG/PDF figures.

Next, read [the mode-by-mode guide](USER_GUIDE.md).
