*! version 1.5.1  01aug2026 (runs the donor-support self-test of ppsynth_core
*! 2.5.2+ after the guardrail test. Absent on older cores, which do not define
*! the routine, and absence is not treated as failure, so setup still passes
*! with them; a routine that exists and fails stops setup as the others do.)
*! version 1.5.0  18jul2026 (adds closing freeze advisory, IZ Task-6 finding; was 1.4.0-w  13jul2026  (wording only: the install prompt is now
*! OS-aware ahead of the first Windows field test (IZ desktop). No logic.
*! version 1.4.0  12jul2026  (PROMOTED after the KG gauntlet: CLT gate, empty
*! hunt, auto-rebind, version window, Intel pin path, and the native happy
*! path all field-verified on one machine in one evening. Rosetta advisory
*! (1.3.3) not yet observed live (KG switched native before triggering it);
*! logic is display-only.
*! version 1.3.3-dev  12jul2026  (ROSETTA DETECTION. Trigger: KG field test
*! round 4 -- the 'Intel Mac' was an M3 Pro running Stata under Rosetta
*! translation, so every child process (python, pip) shopped for Intel
*! wheels. Setup now checks sysctl.proc_translated when uname reports
*! x86_64 on macOS and ADVISES switching Stata to native (Get Info ->
*! uncheck Open using Rosetta) while still proceeding with the Intel pin,
*! which runs correctly under Rosetta if the user stays translated.
*! version 1.3.2-dev  12jul2026  (INTEL-MAC SUPPORT + NEVER BUILD FROM SOURCE
*! + GRACEFUL DEGRADE. Trigger: KG field test round 3 -- numba dropped macOS
*! x86_64 wheels after 0.62.1, so on Intel Macs pip source-builds llvmlite
*! and dies on cmake regardless of Python version. Setup now (a) probes the
*! chip shell-side, (b) on Intel Macs pins numba==0.62.1 / numpy<2.4 (the
*! last Intel wheel train), (c) passes --only-binary=:all: so pip can never
*! attempt a source build, and (d) if numba is unobtainable, WARNS and
*! completes setup on the reference engine, which ppsynth.ado already falls
*! back to automatically (fits identical, placebo suites slower).
*! version 1.3.1-dev  12jul2026  (adds a version CEILING: numba/llvmlite lag
*! new Python releases, so the supported window is 3.10-3.13 (bump the cap
*! in _PPSU_MAXMIN below when numba adds 3.14 wheels). Trigger: KG field
*! test round 2 -- python.org's front page installed 3.14, auto-rebind
*! bound it, and pip tried to BUILD llvmlite from source (no wheel), dying
*! on cmake. Hunt now prefers the newest Python INSIDE the window; too-new
*! gets its own diagnosis. 1.3.0 auto-rebind + no-healthy-python branches
*! both field-verified by KG before this.
*! version 1.3.0-dev  12jul2026  (AUTO-REBIND: interpreter
*! health is now probed SHELL-SIDE so Stata's Python is never initialized
*! before a rebind decision; on a bad binding, setup hunts standard install
*! locations for a healthy Python >=3.10 and rebinds AUTOMATICALLY via
*! set python_exec, permanently. Zero restarts on the common path; one
*! restart only if this session already initialized Python. If no healthy
*! Python exists, prints the install recipe and binds automatically on the
*! rerun. Certify on a machine with a bad/CLT binding before promotion.
*! version 1.2.0  12jul2026  (obsolete-Python detection + rebind recipe;
*! trigger: KG field test, Xcode CommandLineTools 3.9 pip-succeeds trap.)
*! version 1.1.0  06jul2026  (adds scipy dep, post-install sys.path refresh, quote fixes)
*! Usage:  ppsynth_setup            (diagnose, install missing pieces, self-test)
*!         ppsynth_setup, check     (diagnose only, change nothing)
*!
*! Design rule: every failure prints exactly one actionable line.
*! No stack traces reach the user.

program define ppsynth_setup, rclass
    version 16
    syntax [, CHECK]

    display as text ""
    display as text "ppsynth setup " _dup(50) "-"

    * ---- Step 1: Stata version -------------------------------------------
    if `c(stata_version)' < 16 {
        display as error "FAIL  Stata 16 or newer is required (you have `c(stata_version)')."
        display as error "      ppsynth uses Stata's built-in Python integration (added in 16)."
        exit 9
    }
    display as result "ok    Stata `c(stata_version)'"

    * ---- Step 2: Python binding ------------------------------------------
    capture python query
    if _rc {
        display as error "FAIL  Stata cannot find a Python installation."
        display as error "      Fix: install Python from https://www.python.org/downloads/"
        display as error "      (or Anaconda), restart Stata, and rerun ppsynth_setup."
        display as error "      If Python is installed but undetected, type:"
        display as error "        python search"
        display as error "      then bind one with:  set python_exec <path>, permanently"
        exit 9
    }
    * capture the bound executable path
    quietly python query
    local pyexec "`r(execpath)'"
    if "`pyexec'" == "" {
        * older r() layout fallback
        capture python: import sys; from sfi import Macro; Macro.setLocal("pyexec", sys.executable)
    }
    display as result "ok    Python bound: `pyexec'"

    * ---- Step 2b: interpreter health, probed SHELL-SIDE ---------------------
    * Nothing here may run a `python:` command: initializing embedded Python
    * locks `set python_exec` for the whole session, and this step exists to
    * rebind. All probing goes through the OS shell instead.
    _ppsu_probe "`pyexec'"
    local pymaj = r(maj)
    local pymin = r(min)
    local isclt = strpos("`pyexec'", "CommandLineTools") > 0
    * supported window: numba/llvmlite publish wheels for 3.10-3.13 today.
    * When numba announces 3.14 support, raise this cap and nothing else.
    local _PPSU_MAXMIN = 13
    local tooold = (`pymaj' < 3) | (`pymaj' == 3 & `pymin' < 10) | (`pymaj' == 0)
    local toonew = (`pymaj' > 3) | (`pymaj' == 3 & `pymin' > `_PPSU_MAXMIN')
    local bad = `tooold' | `toonew' | `isclt'

    if `bad' {
        if `toonew' & !`isclt' {
            display as text "..    bound Python (`pymaj'.`pymin') is NEWER than the numba"
            display as text "      compiler currently supports (3.10-3.`_PPSU_MAXMIN'); pip would try"
            display as text "      to build llvmlite from source and fail."
        }
        else if `isclt' {
            display as text "..    bound Python is the Xcode CommandLineTools system Python"
            display as text "      (`pymaj'.`pymin'); modern numpy/scipy/numba cannot run there."
        }
        else {
            display as text "..    bound Python (`pymaj'.`pymin') is too old for modern"
            display as text "      numpy/scipy/numba (3.10+ required)."
        }
        display as text "..    hunting for a Python in the supported window (3.10-3.`_PPSU_MAXMIN')"

        * ---- candidate list (numbered locals; paths may contain spaces) ----
        local nc = 0
        capture local fwvers : dir "/Library/Frameworks/Python.framework/Versions" dirs "*", respectcase
        if !_rc {
            foreach v of local fwvers {
                local ++nc
                local cand`nc' "/Library/Frameworks/Python.framework/Versions/`v'/bin/python3"
            }
        }
        foreach p in "/opt/homebrew/bin/python3" "/usr/local/bin/python3" "/usr/bin/python3" ///
                     "/opt/miniconda3/bin/python3" "/opt/anaconda3/bin/python3" ///
                     "/opt/miniforge3/bin/python3" {
            local ++nc
            local cand`nc' "`p'"
        }
        foreach base in "/Users/`c(username)'" "/home/`c(username)'" {
            foreach cdir in miniconda3 anaconda3 miniforge3 {
                local ++nc
                local cand`nc' "`base'/`cdir'/bin/python3"
            }
        }
        if "`c(os)'" == "Windows" {
            local lad : environment LOCALAPPDATA
            capture local wvers : dir "`lad'/Programs/Python" dirs "Python3*", respectcase
            if !_rc {
                foreach v of local wvers {
                    local ++nc
                    local cand`nc' "`lad'/Programs/Python/`v'/python.exe"
                }
            }
        }

        * ---- probe candidates, keep the newest healthy one ----
        local best ""
        local bestmaj = 0
        local bestmin = 0
        forvalues i = 1/`nc' {
            if strpos("`cand`i''", "CommandLineTools") continue
            capture confirm file "`cand`i''"
            if _rc continue
            _ppsu_probe "`cand`i''"
            if (r(maj) == 3 & r(min) >= 10 & r(min) <= `_PPSU_MAXMIN') {
                if (r(min) > `bestmin') {
                    local best "`cand`i''"
                    local bestmaj = r(maj)
                    local bestmin = r(min)
                }
            }
        }

        if "`best'" != "" {
            capture set python_exec "`best'", permanently
            if _rc {
                * session has already initialized Python; binding is locked
                display as error "FAIL  found a healthy Python (`bestmaj'.`bestmin') at:"
                display as error "        `best'"
                display as error "      but this Stata session already initialized Python, so the"
                display as error "      binding cannot change now. QUIT Stata, reopen, and rerun"
                display as error "      ppsynth_setup -- it will bind this Python automatically."
                exit 9
            }
            display as result "ok    rebound automatically to Python `bestmaj'.`bestmin':"
            display as result "      `best'"
            local pyexec "`best'"
            local pymaj = `bestmaj'
            local pymin = `bestmin'
        }
        else {
            display as error "FAIL  no Python in the supported window (3.10-3.`_PPSU_MAXMIN') found."
            display as error "      CAUTION: python.org's front-page button installs the newest"
            display as error "      release, which may be AHEAD of what numba supports. Go to"
            display as error "      https://www.python.org/downloads/ and under 'Looking for a"
            display as error "      specific release' pick Python 3.`_PPSU_MAXMIN'. Mac: installer,"
            display as error "      all defaults. Windows: tick 'Add python.exe to PATH'."
            display as error "      Then simply rerun ppsynth_setup -- it will find and bind"
            display as error "      it automatically."
            exit 9
        }
    }

    * ---- Step 3: required packages (numpy, scipy, numba) ------------------
    * scipy is required by numba's linear algebra (numba borrows BLAS from
    * scipy.linalg.cython_blas), so the fast engine cannot compile without it.
    capture python: import numpy
    local need_numpy = _rc != 0
    capture python: import scipy
    local need_scipy = _rc != 0
    capture python: import numba
    local need_numba = _rc != 0

    if (`need_numpy' | `need_scipy' | `need_numba') {
        if "`check'" != "" {
            display as error "FAIL  missing Python package(s):" ///
                cond(`need_numpy', " numpy", "") ///
                cond(`need_scipy', " scipy", "") ///
                cond(`need_numba', " numba", "")
            display as error "      Rerun without the check option to install automatically,"
            display as error "      or run by hand:"
            display as error `"        "`pyexec'" -m pip install --user numpy scipy numba"'
            exit 9
        }
        display as text "..    installing missing package(s) into Stata's Python"
        * chip probe (shell-side): numba dropped macOS Intel wheels after
        * 0.62.1, so Intel Macs must pin the last Intel wheel train.
        local arch ""
        if "`c(os)'" != "Windows" {
            tempfile af
            quietly shell uname -m > "`af'" 2>&1
            capture confirm file "`af'"
            if !_rc {
                tempname ah
                capture file open `ah' using "`af'", read text
                if !_rc {
                    file read `ah' arch
                    capture file close `ah'
                    local arch = trim("`arch'")
                }
            }
        }
        local pkgspec `"numpy scipy numba"'
        if "`c(os)'" == "MacOSX" & "`arch'" == "x86_64" {
            * is this REAL Intel, or Apple Silicon translated by Rosetta?
            local rosetta = 0
            tempfile rf
            quietly shell sysctl -in sysctl.proc_translated > "`rf'" 2>&1
            capture confirm file "`rf'"
            if !_rc {
                tempname rh
                capture file open `rh' using "`rf'", read text
                if !_rc {
                    file read `rh' rline
                    capture file close `rh'
                    if trim("`rline'") == "1" local rosetta = 1
                }
            }
            if `rosetta' {
                display as text "NOTE  this Mac has an Apple Silicon chip, but Stata is running"
                display as text "      under Rosetta (Intel translation), so Python and pip"
                display as text "      inherit the Intel personality. ppsynth will work this"
                display as text "      way, but native is faster for EVERYTHING in Stata:"
                display as text "      quit Stata, Applications -> right-click Stata -> Get"
                display as text "      Info -> uncheck 'Open using Rosetta', relaunch, and"
                display as text "      rerun ppsynth_setup to get current Apple Silicon wheels."
                display as text "      Proceeding under Rosetta with the Intel pin for now."
            }
            else {
                display as text "..    Intel Mac detected: pinning numba==0.62.1, the last"
                display as text "      release with Intel wheels (numba is Apple-Silicon-only"
                display as text "      after 0.62)."
            }
            local pkgspec `""numpy<2.4" scipy "numba==0.62.1""'
        }
        * install with THE SAME python Stata is bound to -- the single most
        * common wrong-environment failure is pip-installing into another one.
        * --only-binary forbids source builds: pip either finds a wheel or
        * fails fast and readably (never the cmake/llvmlite death spiral).
        shell "`pyexec'" -m pip install --user --quiet --only-binary=:all: `pkgspec' 
        * CRITICAL: Stata's embedded Python fixed sys.path when it started,
        * BEFORE pip created the user-site directory, so a first-time install
        * is invisible to this session unless we add the directory now.
        capture python: import site; site.addsitedir(site.getusersitepackages())
        capture python: import numpy
        if _rc {
            display as error "FAIL  numpy still not importable after install."
            if (`pymaj' == 3 & `pymin' > `_PPSU_MAXMIN') | `pymaj' > 3 {
                display as error "      The bound Python (`pymaj'.`pymin') is newer than numba"
                display as error "      supports (3.10-3.`_PPSU_MAXMIN'). Install Python 3.`_PPSU_MAXMIN' from"
                display as error "      python.org ('Looking for a specific release'), QUIT Stata,"
                display as error "      reopen, and rerun ppsynth_setup -- it will rebind"
                display as error "      automatically."
                exit 9
            }
            display as error "      Most common cause: the bound Python (`pymaj'.`pymin' at"
            display as error "      `pyexec')"
            display as error "      cannot run modern numpy. The durable fix is to bind a"
            display as error "      current Python: install from python.org, QUIT Stata"
            display as error "      completely, reopen, then"
            display as error "        python search"
            display as error "        set python_exec <new path>, permanently"
            display as error "      restart Stata, and rerun ppsynth_setup."
            display as error "      To debug this Python instead, run by hand and read pip:"
            display as error `"        "`pyexec'" -m pip install --user numpy"'
            exit 9
        }
        capture python: import scipy
        local noscipy = _rc != 0
        capture python: import numba
        local nonumba = (_rc != 0) | `noscipy'
    }
    else {
        local nonumba = 0
    }
    capture python: import numba
    local nonumba = cond(_rc != 0, 1, `nonumba')
    if `nonumba' {
        display as text "WARN  the fast (numba) engine is not available on this machine"
        display as text "      (no compatible numba wheel for this OS/chip/Python)."
        display as text "      ppsynth will run on the reference engine automatically."
        display as text "      Results are identical; single fits are slower and large"
        display as text "      placebo suites can take a long time."
        python: from sfi import Macro; import numpy; ///
            Macro.setLocal("vers", "numpy " + numpy.__version__ + " (reference engine)")
    }
    else {
        python: from sfi import Macro; import numpy, numba; ///
            Macro.setLocal("vers", "numpy " + numpy.__version__ + ", numba " + numba.__version__)
    }
    display as result "ok    `vers'"

    * ---- Step 4: locate the compute engines --------------------------------
    capture quietly findfile ppsynth_core.py
    if _rc {
        display as error "FAIL  ppsynth_core.py not found on the adopath."
        display as error "      Reinstall the package:  net install ppsynth, replace"
        exit 9
    }
    local corepath "`r(fn)'"
    display as result "ok    reference engine found: `corepath'"

    capture quietly findfile ppsynth_fast.py
    if _rc {
        display as error "FAIL  ppsynth_fast.py not found on the adopath."
        display as error "      Reinstall the package:  net install ppsynth, replace"
        exit 9
    }
    local fastpath "`r(fn)'"
    capture quietly findfile fast_core.py
    if _rc {
        display as error "FAIL  fast_core.py not found on the adopath (ppsynth_fast.py"
        display as error "      needs it in the same folder). Reinstall the package."
        exit 9
    }
    display as result "ok    fast engine found: `fastpath'"

    * ---- Step 5: self-test on an embedded toy panel ----------------------
    * Two outcomes, five donors, ten pre-periods: fits in ~a second.
    * Reference engine first (pure Python, no JIT, correctness baseline),
    * then the fast engine ppsynth actually runs by default -- this is the
    * step that compiles and warms numba's JIT cache so the user's first
    * real fit isn't paying compile time on top of the fit itself.
    display as text "..    running self-test on the reference engine"
    capture noisily python: exec(open(r"`corepath'").read()); _ppsynth_selftest()
    if _rc {
        display as error "FAIL  reference self-test errored. Please report this output to"
        display as error "      the authors (kevin.grier@ttu.edu) -- include OS and Python version."
        exit 9
    }
    capture noisily python: _ppsynth_selftest_guardrail()
    if _rc {
        display as error "FAIL  reference guardrail self-test errored. Please report this"
        display as error "      output to the authors (kevin.grier@ttu.edu)."
        exit 9
    }
    * Donor-support self-test, added in 2.5.3. Cores older than 2.5.2 do not
    * define this routine, so its absence is not an error and setup still
    * passes with them; a routine that exists and fails is a hard failure.
    capture python: assert "_ppsynth_selftest_support" in dir()
    if _rc == 0 {
        capture noisily python: _ppsynth_selftest_support()
        if _rc {
            display as error "FAIL  support-check self-test errored. Please report this"
            display as error "      output to the authors (kevin.grier@ttu.edu)."
            exit 9
        }
    }
    display as result "ok    reference self-test passed (fit reproduced reference values)"

    if `nonumba' {
        display as text "..    skipping fast-engine self-test (numba unavailable);"
        display as text "      ppsynth will use the reference engine on this machine."
        display as text _dup(64) "-"
        display as text ""
        display as text "One thing to know before your first -inference- run: the placebo"
        display as text "loop blocks Stata's interface for its full duration (typically 1-5"
        display as text "minutes). Stata may show 'not responding' (Windows) or a spinning"
        display as text "beachball (macOS) the whole time, and on Windows all output appears"
        display as text "only when the run completes. This is normal. Do not close Stata;"
        display as text "the command returns on its own. (Also documented: help ppsynth,"
        display as text "Troubleshooting.)"
        display as text ""
        display as result "ppsynth is ready (reference engine). Try:  help ppsynth"
        return local status "ok_reference_engine"
        exit
    }
    display as text "..    running self-test on the fast (numba) engine -- this call also"
    display as text "      compiles numba's JIT cache, so it is the slowest ppsynth call"
    display as text "      you will ever make; every later call reuses the cache."
    capture noisily python: import os as _o, sys as _s; ///
        _s.path.insert(0, _o.path.dirname(r"`fastpath'")); ///
        exec(open(r"`fastpath'").read()); _ppsynth_fast_selftest()
    if _rc {
        display as error "FAIL  fast-engine self-test errored. Please report this output to"
        display as error "      the authors (kevin.grier@ttu.edu) -- include OS and Python version."
        display as error "      ppsynth will still run using the reference engine, but slowly."
        exit 9
    }
    capture noisily python: _ppsynth_fast_selftest_guardrail()
    if _rc {
        display as error "FAIL  fast-engine guardrail self-test errored. Please report this"
        display as error "      output to the authors (kevin.grier@ttu.edu)."
        exit 9
    }
    display as result "ok    fast-engine self-test passed and JIT cache is warm"

    display as text _dup(64) "-"
    display as text ""
    display as text "One thing to know before your first -inference- run: the placebo"
    display as text "loop blocks Stata's interface for its full duration (typically 1-5"
    display as text "minutes). Stata may show 'not responding' (Windows) or a spinning"
    display as text "beachball (macOS) the whole time, and on Windows all output appears"
    display as text "only when the run completes. This is normal. Do not close Stata;"
    display as text "the command returns on its own. (Also documented: help ppsynth,"
    display as text "Troubleshooting.)"
    display as text ""
    display as result "ppsynth is ready. Try:  help ppsynth"
    return local status "ok"
end

* ---- shell-side version probe: never initializes Stata's embedded Python ----
* Runs `<path> --version` through the OS shell, parses "Python X.Y", returns
* r(maj), r(min); (0, 0) when the probe fails for any reason.
program define _ppsu_probe, rclass
    version 16
    args pypath
    return scalar maj = 0
    return scalar min = 0
    tempfile vf
    if "`c(os)'" == "Windows" {
        quietly shell "`pypath'" --version > "`vf'" 2>&1
    }
    else {
        quietly shell "`pypath'" --version > "`vf'" 2>&1
    }
    capture confirm file "`vf'"
    if _rc exit
    tempname fh
    capture file open `fh' using "`vf'", read text
    if _rc exit
    file read `fh' line
    capture file close `fh'
    if regexm(`"`line'"', "Python ([0-9]+)\.([0-9]+)") {
        return scalar maj = real(regexs(1))
        return scalar min = real(regexs(2))
    }
end
