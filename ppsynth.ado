*! version 2.6.0 build 14aug2026-final  (realized weight pooling headline; mass profile
*! becomes the -massprofile- option)
*! The default display now leads with two lines: the realized weight pooling
*! of the final estimator (percent reduction in weight dispersion relative to
*! separate fitting) and the middle 50% of predictive mass on the pooling
*! scale. The lambda-grid mass table moved behind the new -massprofile-
*! option, which also prints per-expert pooling percentages and a note that
*! the pooling delivered by a given lambda is panel-specific. New returns:
*! r(realized_pooling), r(pooling_q25), r(pooling_q75), r(pooling_grid).
*! Estimator unchanged; reporting only. Requires ppsynth_core/_fast 2.6.0
*! for the new quantities; older cores display the pre-2.6.0 fallback line.
*! version 2.5.3  01aug2026  (support check surfaced; solver settings unified)
*! Two changes, both originating in ppsynth_core.py:
*! (1) NEW donor-support caution. For each outcome the engine counts the
*!     pre-treatment periods in which the treated unit's value falls outside
*!     the donor min-max range for that period. Nonnegative weights summing
*!     to one cannot reach outside that range, so those periods cannot be
*!     matched in levels by any admissible weights. The caution names the
*!     offending outcome(s) with counts and shares, fires on ANY violation,
*!     is report-only, and is returned in r(support_warning). Displayed
*!     before the fittability caution, since it is a statement about the data
*!     rather than about a tuning choice.
*! (2) The reference engine's solver settings now match the numba engine's,
*!     so the two return bit-identical results (verified 0.00e+00 on the
*!     paper's applications, per-expert and end to end). No front-end change
*!     is required by this and no reported number moves; recorded here
*!     because r(engine_note) no longer implies any numerical difference.
*! Backward compatible in both directions: an older core returns no
*! support_warning key and nothing is displayed.
*! version 2.5.1  18jul2026  (CERTIFIED IZ Windows Task 6: numbers identical,
*! saving() perfect, gph files reopen; warning-timing finding resolved as
*! platform event-loop limit, mitigated via displayflush + help
*! Troubleshooting + setup advisory. Was 2.5.1-dev 14jul2026: DISPLAY LAYER ONLY, from IZ Windows field
*! log 2026-07-14. (1) -inference- now prints an UPFRONT WARNING before the
*! Python hand-off (J+1 re-estimation count from the actual pool, expected
*! minutes, frozen-UI note naming both symptoms: macOS beachball / Windows
*! 'not responding', and 'Do not close Stata') plus a 'completed in Xm Ys'
*! line on return (IZ entry 2: the Windows dialog offers a kill button on a
*! healthy 4-minute run; KG: Mac shows the beachball for the same block).
*! Elapsed is clock()-based, second resolution, midnight-safe, no Stata
*! timers touched. (2) NEW saving(stub): every graph -fig- draws is also
*! saved as stub_<kind>.gph (mass/cv/paths/gaps as applicable) in the
*! working directory; saving() implies -fig-; loud on failure; saved list
*! printed (IZ suggestion: survives an accidental viewer close and feeds
*! one-click replication scripts). NUMERICS UNTOUCHED. CERTIFY (IZ, same
*! Windows box): rerun Germany with -inference fig saving(germ)-, check the
*! warning prints before the freeze ON MAC/CONSOLE (Windows GUI buffers
*! all output until the Python call returns -- event-loop limit, not a
*! bug; documented in help Troubleshooting + setup advisory, IZ 18jul2026;
*! displayflush() retained, correct where the event loop allows), elapsed
*! prints after, and
*! germ_mass.gph germ_paths.gph germ_gaps.gph exist and reopen.)
*! version 2.5.0  13jul2026  (PROMOTED: KG certified both runs on the Germany
*! panel — line at 1989 default / 1990 under likesynth, strict p's with
*! zeros, both per-period tables formatting clean at K=5. Three KG features:
*! (1) figure treatment line now drawn at the LAST PRE-TREATMENT period by
*! default; new -likesynth- option draws it at the first treated period AND
*! forces convention(strict), reproducing the synth/synth_runner
*! presentation (-linepre- removed: it is the default now). (2) new
*! -effects- option prints a per-period effects table (post years x
*! outcomes, treated minus synthetic, original scale) and returns
*! r(effects). (3) with -inference-, -effects- also prints per-period
*! p-values (each post period: |standardized gap| of treated ranked among
*! placebos', same convention as the headline tests) and returns
*! r(pp_pvals). Per Section 6D these are descriptive; the help file says so.
*! version 2.4.0  12jul2026  (PROMOTED: profile display + cue certified firing
*! on KG native-M3 Germany run; inference+fig certified <3 min for 20-donor
*! whole-pipeline suite; numbers reproduce the paper to 8 decimals. One
*! cosmetic item pending an eyeball: the 'inf' label + column spacing of
*! 2.3.2 (trivial; verify on next run).
*! version 2.3.2-dev  12jul2026  (display polish: pooled-corner lambda is a
*! 1e6 sentinel, now labeled 'inf' (threshold 1e5); hard space separator
*! between profile columns so full-width labels cannot collide (KG's run
*! showed '10     301.0e+06'). Profile + cue confirmed FIRING by KG run.
*! version 2.3.1-dev  12jul2026  (fixes v2.3.0 display bug: mass profile was
*! checked against a tempname created only later in the return block, so the
*! profile + reading cue NEVER printed and the old fallback line showed
*! (caught by KG's Germany run). Mass/grid now staged inside the display
*! block from _ppd_am_ / r(). Certify: rerun ppsynth_example.do, expect the
*! two-row profile + 'interior profile' cue in the stock output.
*! version 2.3.0  12jul2026  (field-certified: IZ run 2026-07-12, quicktest +
*! Germany example + fig/linepre/inference + three further datasets, all clean)
*! New in 2.3.0: mass profile printed in default output with a reading cue
*! (RA friction log, entry 2); -linepre- draws figure treatment lines at the
*! last pre-treatment period instead of the first treated period (entry 1).
*! version 2.2.0  07jul2026  (numerically certified against field-tested
*! 2.1.0 on Stata 18 MP/macOS: dev-test 5/5, every pre-existing r() result
*! identical, graphs eyeball-verified; see README ppsynth_dev section for
*! the certification history)
*! Default tuning: leave-one-out EWA aggregation over the lambda grid
*! (exact corners included). Options: method(cv), lambda(#), inference,
*! fig (native twoway graphs: mass profile or CV curve, treated-vs-
*! synthetic paths, gap paths with placebo spaghetti under -inference-).
*! New in 2.2.0: -fig-; stored results r(times), r(y_treated), r(y_synth),
*! r(att_path), and r(plgaps1..K) under -inference-. Joint p-values and
*! fig curves travel via global staging matrices/macros (the sfi r()
*! hand-off lost early-set r() values on the certification machine).
*! Requires Stata 16+, Python with numpy, scipy, and numba; ppsynth_fast.py,
*! fast_core.py, and ppsynth_core.py on the adopath (fast is the engine;
*! core is a fallback if numba is unavailable and the correctness reference).

program define ppsynth, rclass
    version 16
    syntax varlist(numeric min=1) [if] [in], ///
        TRUnit(real) TRPeriod(real) ID(varname numeric) Time(varname numeric) ///
        [ METHod(string) LAMbda(string) HOLDout(integer 0) INFerence ///
          CONVention(string) FIG LIKEsynth EFFects SAVing(string) MASSprofile ]

    if "`method'" == "" local method "aggregate"
    if `"`saving'"' != "" & "`fig'" == "" local fig "fig"
    if "`likesynth'" != "" {
        if "`convention'" != "" & "`convention'" != "strict" {
            display as error "likesynth implies convention(strict); drop one of the two options"
            exit 198
        }
        local convention "strict"
    }
    if "`convention'" == "" local convention "phipson_smyth"
    if "`lambda'" == "" local lambda "none"

    marksample touse
    markout `touse' `id' `time' `varlist'

    quietly findfile ppsynth_fast.py
    local corepath "`r(fn)'"

    quietly count if `id' == `trunit' & `touse'
    if r(N) == 0 {
        display as error "treated unit `trunit' not found in `id'"
        exit 459
    }

    local K : word count `varlist'
    local doinf = ("`inference'" != "")

    * ---- inference warning (v2.5.1, IZ field log entry 2 + KG) ------------
    * Printed BEFORE the Python hand-off: the embedded call blocks Stata's
    * UI thread for the whole placebo loop, and both OSes dress that up as
    * a hang (macOS beachball, Windows 'not responding' + kill button).
    if `doinf' {
        quietly tab `id' if `touse'
        local _pp_nunits = r(r)
        display as text ""
        display as text "  Running placebo inference: `_pp_nunits' full pipeline re-estimations."
        display as text "  This typically takes 1-5 minutes depending on hardware and panel size."
        display as text "  Stata's interface may appear frozen while Python computes"
        display as text "  (macOS: spinning beachball; Windows: 'not responding')."
        display as text "  The computation is proceeding. Do not close Stata."
        display as text ""
        * v2.5.1 IZ Task-6 fix: force the Results window to render the
        * warning BEFORE the blocking Python call. Without this flush,
        * Windows GUI Stata buffers the block and prints it only after
        * the freeze ends, defeating its purpose (IZ report 2026-07-17).
        mata: displayflush()
        local _pp_t0 = clock(c(current_date) + " " + c(current_time), "DMYhms")
    }
    python: _ppsynth_run("`id'", "`time'", "`varlist'", `trunit', `trperiod', ///
        "`method'", "`lambda'", `holdout', `doinf', "`convention'", ///
        "`touse'", "`corepath'")

    * ---- inference elapsed (v2.5.1) ----------------------------------------
    if `doinf' {
        local _pp_t1 = clock(c(current_date) + " " + c(current_time), "DMYhms")
        local _pp_el = round((`_pp_t1' - `_pp_t0')/1000)
        if `_pp_el' < 0 local _pp_el = `_pp_el' + 86400
        if `_pp_el' >= 60 {
            local _pp_elfmt = string(floor(`_pp_el'/60)) + "m " + string(mod(`_pp_el',60)) + "s"
        }
        else local _pp_elfmt "`_pp_el's"
        display as text "  placebo inference completed in `_pp_elfmt'."
    }

    if "`engine_note'" != "" {
        display as error "`engine_note'"
    }

    * ---- joint p-value channel resolution (dev; field bug 2026-07-07) ----
    * Primary: global staging matrix _ppd_pj_ -- the channel field-certified
    * by run 2 (it fixed the cv-curve loss). Fallback 1: glue macros
    * pjmax/pjmean. Fallback 2: r() scalars. `pjsrc' records the winner and
    * is printed as a dev diagnostic so the field log shows which channel
    * delivered.
    local pjsrc "none"
    tempname PJ
    capture matrix `PJ' = _ppd_pj_
    capture matrix drop _ppd_pj_
    capture confirm matrix `PJ'
    if !_rc & `doinf' {
        local pjmax  = `PJ'[1,1]
        local pjmean = `PJ'[1,2]
        local pjsrc "matrix"
    }
    else if "`pjmax'" != "" {
        local pjsrc "macro"
    }
    else {
        capture local pjmax  = r(p_joint_max)
        capture local pjmean = r(p_joint_mean)
        if "`pjmax'" != "" & "`pjmax'" != "." local pjsrc "r()"
    }

    tempname tau pre gam
    matrix `tau' = r(tau)
    matrix `pre' = r(pre_rmspe)

    display as text ""
    display as text "Partial-pooling synthetic control (`K' outcomes, method = `method')"
    display as text "{hline 64}"
    display as text "  pre: " as result r(T0) as text "   post: " as result r(T1) ///
        as text "   donors: " as result r(N0)
    display as text "{hline 64}"
    if `doinf' {
        tempname pv
        matrix `pv' = r(p_outcome)
        * pjmax/pjmean resolved in the channel block above (matrix > macro
        * > r(); field bug 2026-07-07: early r() scalars and, in run 2,
        * apparently the macro channel failed to deliver these two values)
        display as text %~14s "outcome" %28s "mean post-treatment effect" %13s "pre-RMSPE" %12s "placebo p"
        forvalues k = 1/`K' {
            local v : word `k' of `varlist'
            display as text %~14s "`v'" as result %28.4g `tau'[1,`k'] ///
                %13.4g `pre'[1,`k'] %12.3f `pv'[1,`k']
        }
        display as text "{hline 64}"
        display as text "  joint p (mean stat) = " as result %6.3f `pjmean' ///
            as text "    joint p (max stat) = " as result %6.3f `pjmax'
    }
    else {
        display as text %~14s "outcome" %28s "mean post-treatment effect" %13s "pre-RMSPE"
        forvalues k = 1/`K' {
            local v : word `k' of `varlist'
            display as text %~14s "`v'" as result %28.4g `tau'[1,`k'] %13.4g `pre'[1,`k']
        }
        display as text "{hline 64}"

    }
    if "`method'" == "aggregate" {
        * stage the mass + grid HERE: the return-block tempnames (line ~173)
        * do not exist yet at display time (v2.3.0 bug: the check below always
        * failed and the fallback line printed instead of the profile).
        tempname AMd LGd
        capture matrix `AMd' = _ppd_am_
        if _rc capture matrix `AMd' = r(agg_mass)
        capture matrix `LGd' = r(lam_grid)
        capture confirm matrix `AMd'
        local am_ok = _rc == 0
        capture confirm matrix `LGd'
        if `am_ok' & _rc == 0 {
            * 2.6.0 display: pooling headline by default; the mass-profile
            * table moved behind the -massprofile- option. The lambda grid
            * stays the estimator's coordinate system; realized pooling is
            * the reporting layer (percent reduction in weight dispersion
            * relative to separate fitting).
            if "`pooling_degenerate'" == "1" {
                display as text "  weights already common at lambda = 0; pooling scale undefined."
                display as text "{hline 64}"
            }
            else if "`realized_pooling'" != "" {
                display as text "  Realized weight pooling: " as result "`realized_pooling'%"
                if "`pooling_q25'" != "" {
                    display as text "  Middle 50% of predictive mass: " ///
                        as result "`pooling_q25'% to `pooling_q75'%" as text " pooling"
                }
                display as text "{hline 64}"
            }
            local hints ""
            if "`inference'" == "" local hints "-inference- for placebo p-values"
            if "`massprofile'" == "" {
                if "`hints'" != "" local hints "`hints', "
                local hints "`hints'-massprofile- for the lambda grid"
            }
            if "`hints'" != "" display as text "  (add `hints')"
            if "`massprofile'" != "" & "`pooling_degenerate'" != "1" {
                local M = colsof(`AMd')
                local labrow ""
                local poolrow ""
                local massrow ""
                forvalues j = 1/`M' {
                    local lj = `LGd'[1,`j']
                    if `lj' >= 1e5 | missing(`lj') local ltxt "inf"
                    else local ltxt : display %5.3g `lj'
                    local ltxt = trim("`ltxt'")
                    local cell : display %6s "`ltxt'"
                    local labrow `"`labrow'`cell'"'
                    local pj : word `j' of `pooling_grid'
                    local ptxt : display %5.0f `pj'
                    local cell : display %6s trim("`ptxt'")
                    local poolrow `"`poolrow'`cell'"'
                    local mj : display %5.1f 100*`AMd'[1,`j']
                    local cell : display %6s trim("`mj'")
                    local massrow `"`massrow'`cell'"'
                }
                display as text ""
                display as text "  Aggregation mass profile:"
                display as text %10s "lambda" as result `"`labrow'"'
                display as text %10s "pool %" as result `"`poolrow'"'
                display as text %10s "mass %" as result `"`massrow'"'
                display as text "    Note: pooling per lambda is panel-specific; see help ppsynth."
            }
        }
        else {
            display as text "  lambda-grid mass in r(agg_mass); option -fig- plots it."
        }
    }
    if "`effects'" != "" {
        tempname EFd PTd PPd
        capture matrix `EFd' = _ppd_eff_
        if _rc capture matrix `EFd' = r(effects)
        capture matrix `PTd' = _ppd_ptimes_
        capture confirm matrix `EFd'
        local ef_ok = _rc == 0
        capture confirm matrix `PTd'
        if `ef_ok' & _rc == 0 {
            local Tp = rowsof(`EFd')
            local Kk : word count `varlist'
            local hdr "    period"
            foreach v of local varlist {
                local ab = abbrev("`v'", 9)
                local cell : display %10s "`ab'"
                local hdr `"`hdr'`cell'"'
            }
            display as text ""
            display as text "  per-period effects (treated minus synthetic, original scale)"
            display as text `"`hdr'"'
            forvalues i = 1/`Tp' {
                local row : display %10.0g `PTd'[`i',1]
                local pad : display %10s trim("`row'")
                local line `"`pad'"'
                forvalues k = 1/`Kk' {
                    local cell : display %10.3g `EFd'[`i',`k']
                    local line `"`line'`cell'"'
                }
                display as result `"`line'"'
            }
            if `doinf' {
                capture matrix `PPd' = _ppd_pp_
                if _rc capture matrix `PPd' = r(pp_pvals)
                capture confirm matrix `PPd'
                if !_rc {
                    display as text ""
                    display as text "  per-period placebo p-values (`convention' convention)"
                    display as text `"`hdr'"'
                    forvalues i = 1/`Tp' {
                        local row : display %10.0g `PTd'[`i',1]
                        local pad : display %10s trim("`row'")
                        local line `"`pad'"'
                        forvalues k = 1/`Kk' {
                            local cell : display %10.2f `PPd'[`i',`k']
                            local line `"`line'`cell'"'
                        }
                        display as result `"`line'"'
                    }
                }
            }
        }
    }
    if "`support_warning'" != "" {
        display as text ""
        display as error "  `support_warning'"
    }
    if "`cv_warning'" != "" {
        display as text ""
        display as error "  `cv_warning'"
    }

    * ---- hand results back ------------------------------------------------
    * NOTE: -return matrix- requires a matrix NAME as its source; an r()
    * reference is not one (found the hard way in the first real-Stata run:
    * every invocation died here with r(101) after printing correct results).
    * Copy each r() matrix into a tempname, then return the tempname.
    * ALL r() reads happen before graphs and before any -return- write.
    tempname G GC TAU PR LG AM CVC PO
    matrix `G'   = r(gamma)
    matrix `GC'  = r(gamma_common)
    matrix `TAU' = r(tau)
    matrix `PR'  = r(pre_rmspe)
    matrix `LG'  = r(lam_grid)
    * Fig-critical curves come via GLOBAL staging matrices (_ppd_am_ /
    * _ppd_cvc_), which have no r() lifecycle, with r() as fallback.
    * Field bug 2026-07-07: r(cv_curve) did not survive the sfi hand-off
    * under method(cv), so the cv graph silently never drew.
    capture matrix `AM'  = _ppd_am_
    if _rc capture matrix `AM'  = r(agg_mass)
    capture matrix `CVC' = _ppd_cvc_
    if _rc capture matrix `CVC' = r(cv_curve)
    capture matrix drop _ppd_am_
    capture matrix drop _ppd_cvc_
    tempname EFR PPR
    capture matrix `EFR' = _ppd_eff_
    if _rc capture matrix `EFR' = r(effects)
    capture matrix `PPR' = _ppd_pp_
    if _rc capture matrix `PPR' = r(pp_pvals)
    capture matrix drop _ppd_eff_
    capture matrix drop _ppd_pp_
    capture matrix drop _ppd_ptimes_
    capture matrix `PO'  = r(p_outcome)
    * dev additions: paths and placebo gaps
    tempname YT YS AP TM
    matrix `YT' = r(y_treated)
    matrix `YS' = r(y_synth)
    matrix `AP' = r(att_path)
    matrix `TM' = r(times)
    local pllist ""
    if `doinf' {
        forvalues k = 1/`K' {
            tempname PL`k'
            capture matrix `PL`k'' = r(plgaps`k')
            local pllist "`pllist' `PL`k''"
        }
    }
    * capture scalars into locals before any -return- statement (defensive:
    * keeps every r() read upstream of every r() write)
    local rlambda = r(lambda)
    local rT0     = r(T0)
    local rT1     = r(T1)
    local rN0     = r(N0)
    * pjmax/pjmean were channel-resolved right after the python call
    local rpjmax  "`pjmax'"
    local rpjmean "`pjmean'"

    * ---- graphs (dev) -----------------------------------------------------
    * Drawn from the captured tempnames only; nothing below reads r().
    * Dispatch on `figkind' (set by the glue: "mass" under aggregation,
    * "cv" under method(cv), "none" under fixed lambda()), never on
    * whether an r() matrix happened to survive. Failures are LOUD.
    if "`fig'" != "" {
        * treatment-line position: last pre-treatment period by default
        * (v2.5.0, KG); -likesynth- draws at the first treated period, the
        * synth/synth_runner presentation
        local xlpos = `trperiod'
        local lnote "vertical line = first treated period"
        if "`likesynth'" == "" {
            local lastpre = .
            forvalues i = 1/`=rowsof(`TM')' {
                if `TM'[`i',1] < `trperiod' & (`TM'[`i',1] > `lastpre' | missing(`lastpre')) {
                    local lastpre = `TM'[`i',1]
                }
            }
            if !missing(`lastpre') {
                local xlpos = `lastpre'
                local lnote "vertical line = last pre-treatment period"
            }
        }
        local _pp_saved ""
        if "`figkind'" == "mass" {
            capture confirm matrix `AM'
            if !_rc {
                _ppsynthg_mass `AM' `LG'
                if `"`saving'"' != "" {
                    graph save ppsynth_mass `"`saving'_mass.gph"', replace
                    local _pp_saved `"`_pp_saved' `saving'_mass.gph"'
                }
            }
            else {
                display as error "  fig: mass-profile data lost in the Python/Stata hand-off; graph skipped (please report)."
            }
        }
        else if "`figkind'" == "cv" {
            capture confirm matrix `CVC'
            if !_rc {
                _ppsynthg_cvcurve `CVC' `LG'
                if `"`saving'"' != "" {
                    graph save ppsynth_cv `"`saving'_cv.gph"', replace
                    local _pp_saved `"`_pp_saved' `saving'_cv.gph"'
                }
            }
            else {
                display as error "  fig: CV-curve data lost in the Python/Stata hand-off; graph skipped (please report)."
            }
        }
        _ppsynthg_paths `YT' `YS' `TM' `K' `xlpos' "`varlist'" "`lnote'"
        if `"`saving'"' != "" {
            graph save ppsynth_paths `"`saving'_paths.gph"', replace
            local _pp_saved `"`_pp_saved' `saving'_paths.gph"'
        }
        if `doinf' {
            _ppsynthg_gaps `AP' `TM' `K' `rN0' `xlpos' "`varlist'" "`pllist'" "`lnote'"
            if `"`saving'"' != "" {
                graph save ppsynth_gaps `"`saving'_gaps.gph"', replace
                local _pp_saved `"`_pp_saved' `saving'_gaps.gph"'
            }
        }
        else {
            display as text "  (gap/placebo plot requires -inference-; skipped)"
        }
        if `"`saving'"' != "" {
            display as text `"  graphs saved:`_pp_saved'"'
        }
    }

    return matrix gamma        = `G'
    return matrix gamma_common = `GC'
    return matrix tau          = `TAU'
    return matrix pre_rmspe    = `PR'
    capture confirm matrix `EFR'
    if !_rc return matrix effects = `EFR'
    capture confirm matrix `PPR'
    if !_rc return matrix pp_pvals = `PPR' 
    return matrix lam_grid     = `LG'
    capture return matrix agg_mass  = `AM'
    capture return matrix cv_curve  = `CVC'
    capture return matrix p_outcome = `PO'
    return matrix y_treated = `YT'
    return matrix y_synth   = `YS'
    return matrix att_path  = `AP'
    return matrix times     = `TM'
    if `doinf' {
        forvalues k = 1/`K' {
            capture return matrix plgaps`k' = `PL`k''
        }
    }
    return scalar lambda = `rlambda'
    return scalar T0     = `rT0'
    return scalar T1     = `rT1'
    return scalar N0     = `rN0'
    * joint p scalars: braced blocks (not one-liners), positioned AFTER the
    * four scalar returns that publish correctly in the field
    if "`rpjmax'" != "" & "`rpjmax'" != "." {
        return scalar p_joint_max  = `rpjmax'
    }
    if "`rpjmean'" != "" & "`rpjmean'" != "." {
        return scalar p_joint_mean = `rpjmean'
    }
    return local  method "`method'"
    return local  outcomes "`varlist'"
    return local  cv_warning "`cv_warning'"
    return local  support_warning "`support_warning'"
    if "`realized_pooling'" != "" {
        return scalar realized_pooling = `realized_pooling'
    }
    if "`pooling_q25'" != "" {
        return scalar pooling_q25 = `pooling_q25'
        return scalar pooling_q75 = `pooling_q75'
    }
    return local  pooling_grid "`pooling_grid'"
    return local  engine_note "`engine_note'"
    return local  cmd "ppsynth"
end

* ---- graph subroutines (dev) ----------------------------------------------
* All work on captured matrices passed by name; preserve/restore around any
* dataset manipulation; graph names are fixed and -replace-d so re-running
* is cheap and idempotent.

program define _ppsynthg_mass
    args massmat gridmat
    local M = colsof(`massmat')
    preserve
    quietly {
        clear
        set obs `M'
        gen idx  = _n
        gen mass = .
        capture label drop _ppdlam
        forvalues j = 1/`M' {
            replace mass = `massmat'[1,`j'] in `j'
            local gv = `gridmat'[1,`j']
            if `gv' >= 1e6 local gtxt "inf"
            else local gtxt : display %9.3g `gv'
            local gtxt = trim("`gtxt'")
            label define _ppdlam `j' "`gtxt'", add
        }
        label values idx _ppdlam
    }
    twoway bar mass idx, ///
        xlabel(1(1)`M', valuelabel angle(45)) ///
        ytitle("EWA mass") xtitle("lambda") ///
        title("Aggregation mass over the lambda grid") ///
        name(ppsynth_mass, replace)
    restore
end

program define _ppsynthg_cvcurve
    args cvmat gridmat
    local M = colsof(`cvmat')
    preserve
    quietly {
        clear
        set obs `M'
        gen idx = _n
        gen cvloss = .
        capture label drop _ppdlam
        forvalues j = 1/`M' {
            replace cvloss = `cvmat'[1,`j'] in `j'
            local gv = `gridmat'[1,`j']
            if `gv' >= 1e6 local gtxt "inf"
            else local gtxt : display %9.3g `gv'
            local gtxt = trim("`gtxt'")
            label define _ppdlam `j' "`gtxt'", add
        }
        label values idx _ppdlam
    }
    twoway connected cvloss idx, ///
        xlabel(1(1)`M', valuelabel angle(45)) ///
        ytitle("leave-future-out loss") xtitle("lambda") ///
        title("CV loss over the lambda grid") ///
        name(ppsynth_cv, replace)
    restore
end

program define _ppsynthg_paths
    args ytr ysy timesm kk trp onames lnote
    if "`lnote'" == "" local lnote "vertical line = first treated period"
    preserve
    quietly {
        clear
        local T = rowsof(`timesm')
        set obs `T'
        svmat double `timesm', names(_ptime)
        svmat double `ytr', names(_ytr)
        svmat double `ysy', names(_ysy)
    }
    local panels ""
    forvalues k = 1/`kk' {
        local v : word `k' of `onames'
        twoway (line _ytr`k' _ptime1, lcolor(navy) lwidth(medthick)) ///
               (line _ysy`k' _ptime1, lcolor(maroon) lpattern(dash)), ///
            xline(`trp', lpattern(dot) lcolor(gs8)) ///
            title("`v'", size(medsmall)) legend(off) ///
            ytitle("") xtitle("") nodraw name(_ppd_p`k', replace)
        local panels "`panels' _ppd_p`k'"
    }
    graph combine `panels', ///
        title("Treated (solid) vs. synthetic (dash)") ///
        note("`lnote'") ///
        name(ppsynth_paths, replace)
    forvalues k = 1/`kk' {
        capture graph drop _ppd_p`k'
    }
    restore
end

program define _ppsynthg_gaps
    args attm timesm kk n0 trp onames plnames lnote
    if "`lnote'" == "" local lnote "vertical line = first treated period"
    preserve
    quietly {
        clear
        local T = rowsof(`timesm')
        set obs `T'
        svmat double `timesm', names(_ptime)
        svmat double `attm', names(_gap)
        forvalues k = 1/`kk' {
            local plm : word `k' of `plnames'
            capture confirm matrix `plm'
            if !_rc {
                svmat double `plm', names(_pl`k'_)
            }
        }
    }
    local panels ""
    forvalues k = 1/`kk' {
        local v : word `k' of `onames'
        capture confirm variable _pl`k'_1
        if !_rc {
            twoway (line _pl`k'_1-_pl`k'_`n0' _ptime1, ///
                        lcolor(gs13 ..) lwidth(vthin ..)) ///
                   (line _gap`k' _ptime1, lcolor(navy) lwidth(medthick)), ///
                yline(0, lpattern(dash) lcolor(gs8)) ///
                xline(`trp', lpattern(dot) lcolor(gs8)) ///
                title("`v'", size(medsmall)) legend(off) ///
                ytitle("") xtitle("") nodraw name(_ppd_g`k', replace)
        }
        else {
            twoway (line _gap`k' _ptime1, lcolor(navy) lwidth(medthick)), ///
                yline(0, lpattern(dash) lcolor(gs8)) ///
                xline(`trp', lpattern(dot) lcolor(gs8)) ///
                title("`v'", size(medsmall)) legend(off) ///
                ytitle("") xtitle("") nodraw name(_ppd_g`k', replace)
        }
        local panels "`panels' _ppd_g`k'"
    }
    graph combine `panels', ///
        title("Gap paths: treated (navy) vs. placebo donors (gray)") ///
        note("whole-pipeline placebo gaps. `lnote'") ///
        name(ppsynth_gaps, replace)
    forvalues k = 1/`kk' {
        capture graph drop _ppd_g`k'
    }
    restore
end

version 16
python:
import os, sys
import numpy as np
from sfi import Data, Matrix, Scalar, SFIToolkit, Macro

def _ppsynth_run(idvar, timevar, outcomes, trunit, trperiod, method, lamstr,
                     holdout, doinf, convention, touse, corepath):
    sys.path.insert(0, os.path.dirname(corepath))
    engine_note = ""
    try:
        import ppsynth_fast as core
    except Exception as e:
        import ppsynth_core as core
        engine_note = (f"NOTE: fast (numba) engine unavailable ({type(e).__name__}: {e}); "
                      f"falling back to the pure-Python reference engine, which is "
                      f"substantially slower, especially with -inference-. "
                      f"Run ppsynth_setup to diagnose.")

    names = outcomes.split()
    ids   = np.array(Data.get(idvar,   selectvar=touse), dtype=float)
    times = np.array(Data.get(timevar, selectvar=touse), dtype=float)
    Y     = {v: np.array(Data.get(v, selectvar=touse), dtype=float) for v in names}

    utime = np.unique(times)
    uids  = np.unique(ids)
    donors = uids[uids != trunit]
    T0 = int((utime < trperiod).sum())
    T  = len(utime)

    Y_tr, Y_dn = [], []
    tmap = {t: j for j, t in enumerate(utime)}
    dmap = {d: j for j, d in enumerate(donors)}
    for v in names:
        tr = np.full(T, np.nan)
        dn = np.full((T, len(donors)), np.nan)
        for i_, t_, y_ in zip(ids, times, Y[v]):
            r = tmap[t_]
            if i_ == trunit:
                tr[r] = y_
            else:
                dn[r, dmap[i_]] = y_
        if np.isnan(tr).any() or np.isnan(dn).any():
            SFIToolkit.errprintln(f"ppsynth: unbalanced panel or missing values in {v}")
            SFIToolkit.exit(459)
        Y_tr.append(tr); Y_dn.append(dn)

    lam = None
    if lamstr not in ("none", ""):
        lam = np.inf if lamstr.lower() in ("inf", ".") else float(lamstr)

    hold = None if holdout <= 0 else holdout
    pjmax_v = pjmean_v = None
    if doinf:
        inf = core.placebo_inference(Y_tr, Y_dn, T0, method=method, lam=lam,
                                     holdout=hold, convention=convention,
                                     outcome_names=names)
        res = inf["treated_fit"]
        Matrix.store("r(p_outcome)", inf["p_outcome"].reshape(1, -1).tolist())
        Matrix.setColNames("r(p_outcome)", names)
        # Joint p-values: stash now, hand off at the END via BOTH the macro
        # channel (primary; field-proven to survive) and end-positioned r()
        # scalars (backup). Field bug 2026-07-07: r() scalars set at THIS
        # point in the glue arrived empty on the Stata side, while the
        # scalars set at the end (lambda/T0/T1/N0) survived.
        pjmax_v  = float(inf["p_joint_max"])
        pjmean_v = float(inf["p_joint_mean"])
        # dev: placebo gap paths, one T x N0 matrix per outcome
        # (placebo_gaps is a list over donors; each entry is a K-list of
        # length-T gap arrays, original scale, donor order = column order)
        for k in range(len(names)):
            plk = np.column_stack([pg[k] for pg in inf["placebo_gaps"]])
            Matrix.store(f"r(plgaps{k+1})", plk.tolist())
        # per-period p-values (v2.5.0): at each post period, |standardized
        # gap| of the treated ranked among the placebos', standardizing each
        # unit by its own pre-RMSPE, mirroring the headline conventions
        attm_ = np.column_stack(res["att_path"])              # T x K
        pp = np.full((T - T0, len(names)), np.nan)
        for k in range(len(names)):
            G_ = np.column_stack([pg[k] for pg in inf["placebo_gaps"]])
            prem_ = np.sqrt(np.mean(G_[:T0] ** 2, axis=0))
            prem_ = np.where(prem_ <= 1e-12, np.nan, prem_)
            ztr_ = np.abs(attm_[T0:, k]) / max(float(res["pre_rmspe"][k]), 1e-12)
            zpl_ = np.abs(G_[T0:, :]) / prem_[None, :]
            J_ = zpl_.shape[1]
            if convention == "strict":
                pp[:, k] = np.nansum(zpl_ > ztr_[:, None], axis=1) / (J_ + 1)
            else:
                pp[:, k] = (1 + np.nansum(zpl_ >= ztr_[:, None], axis=1)) / (J_ + 1)
        Matrix.store("r(pp_pvals)", pp.tolist())
        Matrix.setColNames("r(pp_pvals)", names)
        Matrix.store("_ppd_pp_", pp.tolist())

    else:
        res = core.fit_ppsynth(Y_tr, Y_dn, T0, method=method, lam=lam,
                               holdout=hold, outcome_names=names)

    dn_names = [str(int(d)) if float(d).is_integer() else str(d) for d in donors]
    Matrix.store("r(gamma)", res["gamma"].tolist())
    Matrix.setRowNames("r(gamma)", dn_names)
    Matrix.setColNames("r(gamma)", names)
    Matrix.store("r(gamma_common)", res["gamma_common"].reshape(-1, 1).tolist())
    Matrix.setRowNames("r(gamma_common)", dn_names)
    Matrix.store("r(tau)", res["tau"].reshape(1, -1).tolist())
    Matrix.setColNames("r(tau)", names)
    Matrix.store("r(pre_rmspe)", res["pre_rmspe"].reshape(1, -1).tolist())
    Matrix.setColNames("r(pre_rmspe)", names)
    lg = np.where(np.isinf(res["lam_grid"]), 1e6, res["lam_grid"])
    Matrix.store("r(lam_grid)", lg.reshape(1, -1).tolist())
    figkind = "none"
    if res.get("agg_mass") is not None:
        Matrix.store("r(agg_mass)", res["agg_mass"].reshape(1, -1).tolist())
        # global staging copy: no r() lifecycle, so it cannot be lost in
        # the sfi hand-off; the ado copies it to a tempname and drops it
        Matrix.store("_ppd_am_", res["agg_mass"].reshape(1, -1).tolist())
        figkind = "mass"
    if res.get("cv_curve") is not None:
        Matrix.store("r(cv_curve)", res["cv_curve"].reshape(1, -1).tolist())
        Matrix.store("_ppd_cvc_", res["cv_curve"].reshape(1, -1).tolist())
        figkind = "cv"
    # dev: fitted paths, T x K, original scale; synthetic = treated - gap
    att = np.column_stack(res["att_path"])              # (T, K)
    ytr = np.column_stack(Y_tr)                          # (T, K)
    Matrix.store("r(att_path)", att.tolist())
    Matrix.setColNames("r(att_path)", names)
    Matrix.store("r(y_treated)", ytr.tolist())
    Matrix.setColNames("r(y_treated)", names)
    Matrix.store("r(y_synth)", (ytr - att).tolist())
    Matrix.setColNames("r(y_synth)", names)
    Matrix.store("r(times)", utime.reshape(-1, 1).tolist())
    # per-period effects (v2.5.0): post-period rows of the gap path
    Matrix.store("r(effects)", att[T0:, :].tolist())
    Matrix.setColNames("r(effects)", names)
    Matrix.store("_ppd_eff_", att[T0:, :].tolist())
    Matrix.store("_ppd_ptimes_", utime[T0:].reshape(-1, 1).tolist())
    Scalar.setValue("r(lambda)", 1e6 if np.isinf(res["lam"]) else res["lam"])
    Scalar.setValue("r(T0)", T0)
    Scalar.setValue("r(T1)", T - T0)
    Scalar.setValue("r(N0)", len(donors))
    if pjmax_v is not None:
        Scalar.setValue("r(p_joint_max)",  pjmax_v)
        Scalar.setValue("r(p_joint_mean)", pjmean_v)
        Macro.setLocal("pjmax",  f"{pjmax_v:.17g}")
        Macro.setLocal("pjmean", f"{pjmean_v:.17g}")
        # primary channel (run-2 field-certified for _ppd_cvc_): global
        # staging matrix, no r() lifecycle, read and dropped by the ado
        Matrix.store("_ppd_pj_", [[pjmax_v, pjmean_v]])
    else:
        Macro.setLocal("pjmax",  "")
        Macro.setLocal("pjmean", "")
    Macro.setLocal("figkind", figkind)
    Macro.setLocal("cv_warning", res.get("cv_warning") or "")
    # support caution: absent from cores older than 2.5.2, hence the get()
    Macro.setLocal("support_warning", res.get("support_warning") or "")
    # realized pooling (2.6.0); absent from older cores, hence the get()s
    _rp = res.get("realized_pooling")
    Macro.setLocal("realized_pooling", "" if _rp is None else "%.1f" % _rp)
    _q25 = res.get("pooling_q25"); _q75 = res.get("pooling_q75")
    Macro.setLocal("pooling_q25", "" if _q25 is None else "%.0f" % _q25)
    Macro.setLocal("pooling_q75", "" if _q75 is None else "%.0f" % _q75)
    _pg = res.get("pooling_grid")
    Macro.setLocal("pooling_grid",
                   "" if _pg is None else " ".join("%.1f" % x for x in _pg))
    Macro.setLocal("pooling_degenerate",
                   "1" if res.get("pooling_degenerate") else "0")
    Macro.setLocal("engine_note", engine_note)
end
