# Installing ppsynth (Stata)

## The short version

    net install ppsynth, from(<URL when hosted>)
    ppsynth_setup

If the second command ends with "ppsynth is ready", you are done.

## From a zip or folder (no net install)

Unzip everything into one folder, then in Stata:

    cd "/Users/yourname/Downloads/ppsynth_ra_kit"   // Mac: the folder with ppsynth.ado in it
    * cd "C:/Users/yourname/Downloads/ppsynth_ra_kit"  // Windows equivalent
    ppsynth_setup

The command is `cd` followed by the quoted full path; on a Mac the path
starts with a leading `/Users/...` (there is no `c:` drive). Confirm with
`pwd`, and `ls` should show `ppsynth.ado`.

Working from the folder is the whole trick. Stata finds the ado files and
the Python engines in the current directory, and the worked example
(`ppsynth_example.do`) expects `germany_panel.dta` there too. If you would
rather install permanently, copy the `.ado`, `.sthlp`, and `.py` files to
your PERSONAL ado directory (type `sysdir` to find it) and keep the `.dta`
and `.do` files wherever you like.

## What ppsynth_setup does

One command diagnoses and repairs the environment, printing one line per step:

1. Confirms Stata 16+ (Python integration was added in Stata 16).
2. Confirms Stata can see a Python installation; if not, tells you exactly
   what to install and how to bind it (`python search`, `set python_exec`).
3. Installs numpy, scipy, and numba if missing -- into the *same* Python Stata is
   bound to, which is the single most common thing that goes wrong when
   people pip-install by hand.
4. Confirms the compute engines are on the adopath: the numba-compiled
   fast engine (`ppsynth_fast.py` + `fast_core.py`, what `ppsynth` runs by
   default) and the pure-Python reference engine (`ppsynth_core.py`, the
   correctness baseline and automatic fallback).
5. Runs end-to-end self-tests on an embedded toy panel: first on the
   reference engine, then on the fast engine. The fast-engine test also
   compiles and warms numba's JIT cache, so your first real fit is not
   paying compile time; it is the slowest ppsynth call you will ever make,
   and every later call reuses the cache. Both tests check fits against
   stored invariants, including the fittability guardrail and a regression
   test for solver convergence.

Run `ppsynth_setup, check` to diagnose without changing anything.

## Requirements

- Stata 16 or newer.
- Python 3.8+ (python.org or Anaconda). If you have no Python at all:
  install it, restart Stata, rerun `ppsynth_setup`.
- Internet access the first time (for pip). Air-gapped machines: install
  numpy, scipy, and numba by your usual offline means; `ppsynth_setup, check`
  will confirm.

## If something fails

Every failure prints exactly one actionable line. If the self-test itself
fails, please email the full setup output plus your OS and
`python --version` to kevin.grier@ttu.edu.

## Binding Stata to Python by hand (if setup's automatic path fails)

`ppsynth_setup` handles this automatically, but for users coming from
tools like `scpi` who want to manage the binding themselves:

1. In Stata, `python search` lists every Python installation Stata can
   see. If the list is empty, install Python 3 (python.org or Anaconda)
   and restart Stata.
2. Pick one and bind it permanently, e.g.
   `set python_exec "/opt/miniconda3/bin/python", permanently`
   (conda users: bind the python inside the environment you want, and
   activate that environment before launching Stata from a terminal if
   you use one).
3. Restart Stata and confirm with `python query` -- the `python_exec`
   line should show the executable you chose.
4. Packages must be installed into THAT python. Either rerun
   `ppsynth_setup` (it pips into the bound python) or, in a terminal,
   `/that/exact/python -m pip install numpy scipy numba`.

The single most common failure is two Pythons: pip installed into one
while Stata is bound to another. `python query` is the referee.

**Apple Silicon Macs secretly running Intel Stata (Rosetta).** If your
Mac has an M-series chip but Stata was migrated from an older Intel Mac,
Stata may run under Rosetta translation, making pip shop for Intel wheels.
Setup detects this and says so. The fix is one checkbox: quit Stata,
Applications, right-click Stata, Get Info, uncheck Open using Rosetta,
relaunch. Everything in Stata gets faster, not just ppsynth.

**Intel Macs.** numba stopped shipping Intel-Mac wheels after 0.62.1.
`ppsynth_setup` detects the chip and pins that version automatically. If
even the pinned install fails, setup completes anyway and ppsynth runs on
the pure-numpy reference engine, which produces identical results, just
more slowly (large placebo suites in particular).

**Too-new Pythons.** numba and llvmlite publish wheels a few months
behind each new Python release, so the newest python.org build can be
AHEAD of what the fast engine supports (the supported window is 3.10
through 3.13 as of this writing; `ppsynth_setup` knows the window and
says so). If you need to install Python, pick 3.13 under "Looking for a
specific release" rather than the front-page button.

**Obsolete system Pythons.** If `python query` shows a path containing
`CommandLineTools` (the Xcode system Python, stuck at 3.9) or any Python
older than 3.10, do not try to install packages into it -- modern numpy,
scipy, and numba will not run there even when pip claims success. Install
a current Python from python.org and rebind. Note that the binding cannot
change mid-session: QUIT Stata completely after installing, reopen, then
`python search` and `set python_exec ..., permanently`, and restart once
more before rerunning `ppsynth_setup` (which now detects this case and
prints these steps).

## R and Python users

The same estimator runs natively in Python -- `import ppsynth_fast` for the
numba engine the Stata command uses (recommended for placebo suites), or
`import ppsynth_core` for the pure-NumPy reference -- and in R via
reticulate. The two engines agree to within 3e-5 on fitted aggregation mass
and 1e-5 on estimated effects (the engines take different but individually
converged optimization paths), and the Stata wrapper calls this identical
code, so results agree across platforms to those same tolerances.
