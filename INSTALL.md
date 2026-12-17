# Installing ppsynth

Choose [R](#r), [Stata](#stata), or [Python](#python). All three implement the estimator in Kevin B. Grier's *Meet Me in the Middle: Partial Pooling for Synthetic Control with Multiple Outcomes*. To reproduce the paper, see the [replication guide](replication/README.md).

## R

Install [ppsynth from CRAN](https://CRAN.R-project.org/package=ppsynth) in R 4.1 or later. You do not need Stata, Python, or the GitHub download.

```r
install.packages("ppsynth")
library(ppsynth)
vignette("ppsynth", package = "ppsynth")
```

The [vignette](https://cran.r-project.org/web/packages/ppsynth/vignettes/ppsynth.html) uses the full Germany panel. To reproduce Table 2, restrict the data to years through 1996 before fitting the model and running placebo inference.

## Stata

Use **Stata 16 or later** with Python integration. The setup command looks for Python 3.10 through 3.13. If you need Python, install [Python 3.13](https://www.python.org/downloads/) and restart Stata.

[Download the ZIP](https://github.com/angusgrier/PPSYNTH/archive/refs/heads/main.zip), extract it, and change Stata's working directory to the folder containing `ppsynth.ado`. For example, on a Mac:

```stata
cd "/Users/Kevin/Downloads/PPSYNTH-main"
```

On Windows, the equivalent is `cd "C:/Users/Kevin/Downloads/PPSYNTH-main"`. Replace the example path with your own. Then run:

```stata
which ppsynth
ppsynth_setup
help ppsynth
```

When setup reports `ppsynth is ready`, try the examples from the same directory. **Save any open data first.** The examples load or generate their own data.

```stata
do ppsynth_quicktest.do
do ppsynth_example.do
```

The first example simulates data. The second uses the included `germany_panel.dta`. Germany's realized pooling should be **16.1%**. For Table 2, use the 1990–96 effect window. Property rights ranks second out of 21 units with the default placebo test (p = 0.095).

To run the command from other working directories, copy the two `.ado` files, the `.sthlp` file and the three `.py` files from the repository root into the same directory on your Stata search path. Type `sysdir` to locate your PERSONAL ado directory. Run the examples from the extracted folder so Stata can find the data.

### What setup does

- Checks which Python Stata uses. If that version is unsuitable, setup searches for a supported interpreter and may change Stata's permanent Python setting.
- Installs missing NumPy, SciPy and Numba packages with pip into that interpreter. This step requires internet access unless the packages are already installed. Use `ppsynth_setup, check` to skip package installation.
- Tests the NumPy reference engine. If the fast engine is available, setup also tests it and compiles the Numba routines for reuse.

If setup reports `ppsynth is ready (reference engine)`, you can proceed. The reference engine uses the same estimator but takes longer, especially for placebo inference. During inference Stata may stop responding until the calculations finish.

### If Stata cannot find Python or a package

Run `python query` to identify the interpreter Stata uses and `python search` to list other installations. If you need to switch, start a fresh Stata session and set the path **before** running Python. For example:

```stata
set python_exec "/opt/miniconda3/bin/python", permanently
```

Use a path from your own search results. Restart Stata, run `python query` again and rerun `ppsynth_setup`. Installing packages into another Python environment will not make them available to Stata.

On an Apple Silicon Mac, check whether Stata is running under Rosetta if setup reports an Intel Mac. If so, quit Stata, open **Get Info** on the Stata application, clear **Open using Rosetta** if available and restart. On Intel Macs the setup script requests Numba 0.62.1 and NumPy below 2.4 when installing missing packages.

## Python

[Download and extract the ZIP](https://github.com/angusgrier/PPSYNTH/archive/refs/heads/main.zip). In a terminal, change to the folder containing `ppsynth_core.py` and run the following with the Python interpreter you plan to use. Substitute `python3` for `python` if needed.

```sh
python -m pip install numpy
python -c "from ppsynth_core import fit_ppsynth; print('Reference engine loaded')"
```

For faster fits, particularly when running placebo tests, install SciPy and Numba as well:

```sh
python -m pip install scipy numba
python -c "from ppsynth_fast import fit_ppsynth; print('Fast engine loaded')"
```

Keep `ppsynth_fast.py`, `fast_core.py` and `ppsynth_core.py` together. Run Python from that folder or put it on your Python search path. Both engines accept a list of treated outcome vectors, a matching list of donor matrices (periods by donors), and the number of pretreatment periods, `T0`. Use the same donor order and chronological order for every outcome. See `help(fit_ppsynth)` after importing the function.

If a check fails, [open an issue](https://github.com/angusgrier/PPSYNTH/issues) with the error, operating system and software versions. For Stata, include the output of `python query` and `ppsynth_setup`.
