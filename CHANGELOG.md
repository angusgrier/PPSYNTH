# ppsynth changelog

## December 2026 — documentation and replication

- Added the December working paper, a [replication guide](replication/README.md), and data, code and reference results for the theory, simulations and applications.
- Reran the 17 point grid in six high noise designs using the same draws as the 10 point grid. Appendix E.1 and Figure E.1 now compare identical draws in all 48 designs. The largest absolute change in RMSE is 0.40%. Table 1 is unchanged.
- Linked the [R package on CRAN](https://CRAN.R-project.org/package=ppsynth) and added examples for R, Stata and Python.
- Matched the German placebo example to the 1990–96 window in Table 2. The complete data still run through 2004.
- Updated the citation, Stata help and quick start. The estimator and defaults are unchanged.

## R 0.2.1 (2026-11-08)

Published on CRAN. The R package uses its own version numbers. See its [manual](https://cran.r-project.org/web/packages/ppsynth/ppsynth.pdf) and [vignette](https://cran.r-project.org/web/packages/ppsynth/vignettes/ppsynth.html).

## Stata and Python 2.6.1 (2026-08-25)

Metadata-only release; no numerical or behavioral change. The full
version history moved from starred comments in ppsynth.ado (which
Stata's -which- command prints in its entirety) to this file, so
-which ppsynth- now shows a two-line banner. The help file's stale
internal version stamp (2.2.0) was corrected. Reported by Ivan
Zapata. Engines are byte-identical to 2.6.0.


## 2.6.0 (14aug2026-final)

(realized weight pooling headline; mass profile
becomes the -massprofile- option)
The default display now leads with two lines: the realized weight pooling
of the final estimator (percentage reduction in the distance from each donor’s
average weight relative to separate fitting) and the middle 50% of predictive mass on the pooling
scale. The lambda-grid mass table moved behind the new -massprofile-
option, which also prints per-expert pooling percentages and a note that
the pooling delivered by a given lambda is panel-specific. New returns:
r(realized_pooling), r(pooling_q25), r(pooling_q75), r(pooling_grid).
Estimator unchanged; reporting only. Requires ppsynth_core/_fast 2.6.0
for the new quantities; older cores display the pre-2.6.0 fallback line.

## 2.5.3 (01aug2026)

(support check surfaced; solver settings unified)
Two changes, both originating in ppsynth_core.py:
(1) NEW donor-support caution. For each outcome the engine counts the
pre-treatment periods in which the treated unit's value falls outside
the donor min-max range for that period. Nonnegative weights summing
to one cannot reach outside that range, so those periods cannot be
matched in levels by any admissible weights. The caution names the
offending outcome(s) with counts and shares, fires on ANY violation,
is report-only, and is returned in r(support_warning). Displayed
before the fittability caution, since it is a statement about the data
rather than about a tuning choice.
(2) The reference engine's solver settings now match the numba engine's,
so the two return bit-identical results (verified 0.00e+00 on the
paper's applications, per-expert and end to end). No front-end change
is required by this and no reported number moves; recorded here
because r(engine_note) no longer implies any numerical difference.
Backward compatible in both directions: an older core returns no
support_warning key and nothing is displayed.

## 2.5.1 (18jul2026)

(CERTIFIED IZ Windows Task 6: numbers identical,
saving() perfect, gph files reopen; warning-timing finding resolved as
platform event-loop limit, mitigated via displayflush + help
Troubleshooting + setup advisory. Was 2.5.1-dev 14jul2026: DISPLAY LAYER ONLY, from IZ Windows field
log 2026-07-14. (1) -inference- now prints an UPFRONT WARNING before the
Python hand-off (J+1 re-estimation count from the actual pool, expected
minutes, frozen-UI note naming both symptoms: macOS beachball / Windows
'not responding', and 'Do not close Stata') plus a 'completed in Xm Ys'
line on return (IZ entry 2: the Windows dialog offers a kill button on a
healthy 4-minute run; KG: Mac shows the beachball for the same block).
Elapsed is clock()-based, second resolution, midnight-safe, no Stata
timers touched. (2) NEW saving(stub): every graph -fig- draws is also
saved as stub_<kind>.gph (mass/cv/paths/gaps as applicable) in the
working directory; saving() implies -fig-; loud on failure; saved list
printed (IZ suggestion: survives an accidental viewer close and feeds
one-click replication scripts). NUMERICS UNTOUCHED. CERTIFY (IZ, same
Windows box): rerun Germany with -inference fig saving(germ)-, check the
warning prints before the freeze ON MAC/CONSOLE (Windows GUI buffers
all output until the Python call returns -- event-loop limit, not a
bug; documented in help Troubleshooting + setup advisory, IZ 18jul2026;
displayflush() retained, correct where the event loop allows), elapsed
prints after, and
germ_mass.gph germ_paths.gph germ_gaps.gph exist and reopen.)

## 2.5.0 (13jul2026)

(PROMOTED: KG certified both runs on the Germany
panel — line at 1989 default / 1990 under likesynth, strict p's with
zeros, both per-period tables formatting clean at K=5. Three KG features:
(1) figure treatment line now drawn at the LAST PRE-TREATMENT period by
default; new -likesynth- option draws it at the first treated period AND
forces convention(strict), reproducing the synth/synth_runner
presentation (-linepre- removed: it is the default now). (2) new
-effects- option prints a per-period effects table (post years x
outcomes, treated minus synthetic, original scale) and returns
r(effects). (3) with -inference-, -effects- also prints per-period
p-values (each post period: |standardized gap| of treated ranked among
placebos', same convention as the headline tests) and returns
r(pp_pvals). Per Section 6D these are descriptive; the help file says so.

## 2.4.0 (12jul2026)

(PROMOTED: profile display + cue certified firing
on KG native-M3 Germany run; inference+fig certified <3 min for 20-donor
whole-pipeline suite; numbers reproduce the paper to 8 decimals. One
cosmetic item pending an eyeball: the 'inf' label + column spacing of
2.3.2 (trivial; verify on next run).

## 2.3.2-dev (12jul2026)

(display polish: pooled-corner lambda is a
1e6 sentinel, now labeled 'inf' (threshold 1e5); hard space separator
between profile columns so full-width labels cannot collide (KG's run
showed '10     301.0e+06'). Profile + cue confirmed FIRING by KG run.

## 2.3.1-dev (12jul2026)

(fixes v2.3.0 display bug: mass profile was
checked against a tempname created only later in the return block, so the
profile + reading cue NEVER printed and the old fallback line showed
(caught by KG's Germany run). Mass/grid now staged inside the display
block from _ppd_am_ / r(). Certify: rerun ppsynth_example.do, expect the
two-row profile + 'interior profile' cue in the stock output.

## 2.3.0 (12jul2026)

(field-certified: IZ run 2026-07-12, quicktest +
Germany example + fig/linepre/inference + three further datasets, all clean)
New in 2.3.0: mass profile printed in default output with a reading cue
(RA friction log, entry 2); -linepre- draws figure treatment lines at the
last pre-treatment period instead of the first treated period (entry 1).

## 2.2.0 (07jul2026)

(numerically certified against field-tested
2.1.0 on Stata 18 MP/macOS: dev-test 5/5, every pre-existing r() result
identical, graphs eyeball-verified; see README ppsynth_dev section for
the certification history)
Default tuning: leave-one-out EWA aggregation over the lambda grid
(exact corners included). Options: method(cv), lambda(#), inference,
fig (native twoway graphs: mass profile or CV curve, treated-vs-
synthetic paths, gap paths with placebo spaghetti under -inference-).
New in 2.2.0: -fig-; stored results r(times), r(y_treated), r(y_synth),
r(att_path), and r(plgaps1..K) under -inference-. Joint p-values and
fig curves travel via global staging matrices/macros (the sfi r()
hand-off lost early-set r() values on the certification machine).
Requires Stata 16+, Python with numpy, scipy, and numba; ppsynth_fast.py,
fast_core.py, and ppsynth_core.py on the adopath (fast is the engine;
core is a fallback if numba is unavailable and the correctness reference).
