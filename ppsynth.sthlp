{smcl}
{* *! version 2.6.1 25aug2026}{...}
{title:Title}

{p2colset 5 18 20 2}{...}
{p2col:{cmd:ppsynth} {hline 2}}Partial-pooling synthetic control with multiple outcomes{p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:ppsynth} {varlist} {ifin}{cmd:,} {opt tru:nit(#)} {opt trp:eriod(#)}
{opt id(varname)} {opt t:ime(varname)}
[{opt meth:od(aggregate|cv)} {opt lam:bda(#|inf)} {opt hold:out(#)}
{opt inf:erence} {opt conv:ention(phipson_smyth|strict)} {opt massp:rofile} {opt fig} {opt like:synth} {opt eff:ects} {opt sav:ing(stub)}]

{p 4 6 2}{varlist} lists the outcomes in a balanced panel with one observation
per unit and date. Use at least four pretreatment periods. Requires Stata 16
or later with Python. Keep {cmd:ppsynth_fast.py}, {cmd:fast_core.py} and
{cmd:ppsynth_core.py} in the same directory as {cmd:ppsynth.ado}. Run
{cmd:ppsynth_setup} to check the Python installation, install missing
packages and test the engines. The fast engine uses NumPy, SciPy and Numba.
If it cannot be imported, {cmd:ppsynth} uses the slower NumPy reference
engine. See the {browse "https://github.com/angusgrier/PPSYNTH/blob/main/INSTALL.md":installation guide}.{p_end}

{title:Description}

{pstd}
{cmd:ppsynth} estimates donor weights for each outcome. The weights are
nonnegative and sum to one for each outcome. A penalty pulls each donor's
weights toward that donor's average weight across outcomes. With lambda = 0,
each outcome gets a separate synthetic control. With lambda = inf, all
outcomes use the same weights. Intermediate values allow partial pooling.
The grid is {cmd:0 .01 .03 .1 .3 1 3 10 30 inf}.{p_end}

{pstd}Choose between two ways of using this grid:{p_end}

{phang2}{cmd:method(aggregate)} (the default) averages the donor weights
estimated at each grid point. It leaves out one pretreatment date at a time
to score each fit. Fits with smaller prediction errors receive more weight
in the average. The reported donor weights use the entire pretreatment
period. Use {opt massprofile} to see how much weight each fit receives.{p_end}

{phang2}{cmd:method(cv)} uses holdout cross validation to select one
penalty. It holds out the last {opt holdout(#)} pretreatment periods and
chooses the grid point that best predicts those observations across
outcomes. It then uses the full pretreatment period to estimate donor
weights at that penalty. An outcome that is difficult to predict can have
a large effect on the choice, as in the Bolivia example in Section 5C.{p_end}

{pstd}
{opt lambda(#)} overrides either method. Use a value from the grid; an
off-grid number is mapped to the nearest grid point. Use {cmd:lambda(inf)}
for common weights.{p_end}

{pstd}
Donor-support check: for each outcome, {cmd:ppsynth} counts the pre-treatment
periods in which the treated unit's value falls outside the range spanned by
the donors in that period. Because the weights are nonnegative and sum to one,
the synthetic control cannot reach outside that range, so those periods cannot
be matched in levels by any admissible weights. The check runs on every fit,
uses the raw pre-treatment data and no fitted object, and fires on any
violation at all. It is report-only and never alters the estimator: when it
fires, a caution naming the outcome(s) with counts and shares is displayed and
returned in {cmd:r(support_warning)} (empty string if not triggered). Treat it
as a prompt to inspect the data and the donor pool, not as an error.

{pstd}
Fittability guardrail: if any outcome's pre-period fit is poor enough that its
pre-RMSPE exceeds 0.9 times its own pre-period standard deviation, that outcome
is essentially unfittable from this donor pool. Such an outcome can distort
tuning, especially under CV. The default aggregation estimator was much
less affected in the paper's Bolivia example, but this is not guaranteed. When
this fires under {opt method(cv)}, a caution is displayed naming the
outcome(s) responsible and is also returned in {cmd:r(cv_warning)} (empty
string if not triggered, including whenever {opt method(aggregate)} is used).

{pstd}
{opt inference} reruns the entire chosen pipeline (aggregation or CV,
including tuning) for each donor treated in turn as a placebo, the actual
treated unit returned to the donor pool. Per-outcome p-values compare the
treated unit's post/pre RMSPE ratio against the placebo distribution; joint
p-values use the mean and max of the ratios studentized over all N0+1 units
(treated + all donors, to preserve exchangeability under the sharp null).
{opt convention()} controls the p-value formula:

{phang2}{cmd:convention(phipson_smyth)} (the default) -- p = (1 + the count of placebo ratios at or above the treated ratio) / (N0+1). The smallest possible value is 1/(N0+1). A randomization interpretation requires exchangeability under the null.{p_end}

{phang2}{cmd:convention(strict)} -- p = (the count of placebo ratios strictly above the treated ratio) / (N0+1), the synth-style strict-exceedance count. Can be exactly zero and is anti-conservative; provided for comparability with legacy synth output, not recommended as the primary reported number.{p_end}

{title:Options}

{phang}
{opt massprofile} prints the aggregation mass profile: the lambda grid, each
fit's realized pooling percentage, and its weight in the average, with a note
on the panel-specificity of the lambda-to-pooling translation. Before 2.6.0
this table was part of the default display.


{phang}{opt trunit(#)} value of {it:id} identifying the treated unit (required).

{phang}{opt trperiod(#)} first post-treatment value of {it:time} (required).

{phang}{opt id(varname)} numeric panel-unit identifier (required).

{phang}{opt time(varname)} numeric time variable (required).

{phang}{opt method(string)} {cmd:aggregate} (default) or {cmd:cv}; see
Description.

{phang}{opt lambda(#)} fix the penalty at a grid value instead of tuning it; pass
{cmd:inf} (or {cmd:.}) for the common-weights corner. Overrides
{opt method()}.

{phang}{opt holdout(#)} pre-periods held out for leave-future-out scoring
under {opt method(cv)} (default: max(2, floor(T0/4))). Leave at least three
pretreatment periods for fitting. Has no effect under
{opt method(aggregate)}, which uses leave-one-out instead.

{phang}{opt inference} run placebo (in-space permutation) inference; adds
{cmd:r(p_outcome)}, {cmd:r(p_joint_max)}, {cmd:r(p_joint_mean)} and a
placebo-p column to the display. Cost scales with the number of donors,
since the full pipeline (including tuning) reruns for each one. While the
placebo loop runs, Stata's interface may appear to hang (macOS shows the
spinning beachball, Windows may show a "not responding" dialog). This is
expected: the embedded Python call blocks Stata's window until it returns.
{cmd:ppsynth} prints a warning with the re-estimation count before the loop
starts and an elapsed-time line when it completes. Do not close Stata while
it runs; typical times are one to five minutes on 20-donor panels.

{phang}{opt convention(string)} {cmd:phipson_smyth} (default) or
{cmd:strict}; see Description. Only used with {opt inference}.

{phang}{opt fig} draw native Stata graphs from the fit, each created with
{cmd:name(}...{cmd:, replace)} so re-running is idempotent:
{cmd:ppsynth_mass} (bar chart of EWA mass over the lambda grid under
{cmd:method(aggregate)}) or
{cmd:ppsynth_cv} (leave-future-out loss over the grid, drawn instead under
{cmd:method(cv)}); {cmd:ppsynth_paths} (treated vs. synthetic paths, one
panel per outcome, vertical line at the last pretreatment date by default); and
{cmd:ppsynth_gaps} (gap paths with the whole-pipeline placebo gap paths in
gray; requires {opt inference}, skipped with a note otherwise). All are
plain {help twoway} objects built from the stored matrices below, so any
can be rebuilt or customized from {cmd:r()} without re-estimating. See
{opt saving()} to also write each graph to disk as it is drawn. NOTE
for console/batch sessions: {cmd:graph export} writes only the current
graph; run {cmd:graph display} {it:name} first to export a specific one.

{phang}{opt likesynth} reproduce the {cmd:synth}/{cmd:synth_runner}
presentation: the vertical treatment line in {cmd:ppsynth_paths} and
{cmd:ppsynth_gaps} is drawn at the first treated period (the default is the
last pre-treatment period), and p-values use {opt convention(strict)}, under
which the most extreme unit reports p = 0.00. Useful for side-by-side
comparability with published synth tables and figures. Estimation is
unchanged.

{phang}{opt effects} print the per-period effects table (post-treatment
periods by outcomes, treated minus synthetic, original scale), returned in
{cmd:r(effects)}. Combined with {opt inference}, also print per-period
placebo p-values ({cmd:r(pp_pvals)}): at each post period, the treated
unit's absolute standardized gap is ranked among the placebos' (each unit
standardized by its own pre-treatment RMSPE), under the same convention as
the headline tests. Per-period ranks describe where in time the anomaly
lives; they are not corrected for multiplicity across periods, and
significance claims belong to the joint and full-window statistics.

{phang}{opt saving(stub)} save every graph drawn by {opt fig} to the working
directory as {it:stub}{cmd:_mass.gph} (or {it:stub}{cmd:_cv.gph} under
{cmd:method(cv)}), {it:stub}{cmd:_paths.gph}, and {it:stub}{cmd:_gaps.gph}
(the last with {opt inference} only), each with {cmd:replace}. Specifying
{opt saving()} implies {opt fig}. The stub may include a path; quote it if
it contains spaces. Saved graphs survive an accidental close of the graph
viewer and slot directly into one-click replication scripts, where the
files rather than the session's graph memory are the record.

{title:Reading the output}

{pstd}
The effect column reports the {it:mean post-treatment effect}: the average
of the treated-minus-synthetic gap over the post-treatment periods, on the
outcome's original scale. The per-period path is available with the
{opt effects} option and in {cmd:r(att_path)}.

{pstd}
{it:Realized weight pooling} measures how much closer the final donor
weights are to their averages across outcomes than when each outcome is
fitted separately. If V is the sum of squared deviations from those
averages, the reported percentage is 100 (1 - sqrt(V(final)/V(separate))).
It is zero for separate weights and 100 for common weights. If the
separate estimates already agree, the measure is undefined.{p_end}

{pstd}
{it:Middle 50% of predictive mass} describes the fits used in the average.
Read across the grid in order of increasing penalty. The endpoints are the
pooling percentages of the first fits at which the cumulative averaging
weight reaches 25% and 75%. This is not a confidence interval.{p_end}

{title:Reading the mass profile}

{pstd}
Under {cmd:method(aggregate)}, {opt massprofile} prints each grid value,
the realized pooling at that value and the weight the fit receives in the
final average. The same penalty can produce quite different amounts of
pooling in different applications. Use {cmd:r(realized_pooling)} to compare
the final estimates across applications. The averaging weights are stored
in {cmd:r(agg_mass)} as fractions, not percentages. The weighted median
penalty, {cmd:r(lambda)}, summarizes the averaging weights. It is not a
selected penalty.{p_end}

{pstd}NOTE on retrieving results later: like all r-class results,
{cmd:r(agg_mass)} and friends are cleared by most subsequent commands
(including {cmd:help}). List or copy what you need right after the run,
e.g. {cmd:matrix M = r(agg_mass)}.{p_end}

{title:Troubleshooting}

{pstd}
{bf:If Stata appears frozen during inference:} the placebo loop runs in
embedded Python and blocks Stata's interface for its full duration
(typically 1-5 minutes; macOS shows a spinning beachball, Windows shows
"not responding" and may offer to kill the program). This is normal and
the computation is proceeding. A warning to this effect is printed
before the hand-off; on some configurations the interface may
nevertheless buffer output until the command completes, in which case
the warning and all results appear together at the end. Do not close
Stata; the command returns on its own.


{title:Stored results}

{pstd}{ul:Matrices}{p_end}
{phang}{cmd:r(gamma)}{space 8}donors-by-outcomes weight matrix (rows named
by donor id, columns by outcome).{p_end}
{phang}{cmd:r(gamma_common)}{space 1}each donor's average weight
across outcomes.{p_end}
{phang}{cmd:r(tau)}{space 10}ATT per outcome, original scale.{p_end}
{phang}{cmd:r(pre_rmspe)}{space 3}pre-period RMSPE per outcome, original
scale.{p_end}
{phang}{cmd:r(lam_grid)}{space 4}the lambda grid used (inf stored as 1e6).{p_end}
{phang}{cmd:r(agg_mass)}{space 5}averaging weights over the grid; present only
under {opt method(aggregate)}.{p_end}
{phang}{cmd:r(cv_curve)}{space 5}leave-future-out loss over the grid;
present only under {opt method(cv)}.{p_end}
{phang}{cmd:r(times)}{space 6}T x 1, the time variable's sorted values.{p_end}
{phang}{cmd:r(y_treated)}{space 2}T x K treated-unit outcome paths, original
scale, columns named by outcome; rows ordered as {cmd:r(times)}.{p_end}
{phang}{cmd:r(y_synth)}{space 4}T x K synthetic paths.{p_end}
{phang}{cmd:r(att_path)}{space 3}T x K gap paths (treated {c -} synthetic);
{cmd:r(tau)} is the post-period column mean.{p_end}
{phang}{cmd:r(plgaps}{it:k}{cmd:)}{space 3}T x N0 placebo gap paths for
outcome {it:k}, columns in donor order; present only with
{opt inference}.{p_end}
{phang}{cmd:r(p_outcome)}{space 4}per-outcome placebo p-values; present
only with {opt inference}.{p_end}
{phang}{cmd:r(effects)}{space 5}T1 x K per-period effects (post-period rows
of {cmd:r(att_path)}, original scale); present with {opt effects}.{p_end}
{phang}{cmd:r(pp_pvals)}{space 4}T1 x K per-period placebo p-values under
the active convention; present with {opt effects} + {opt inference}. See
the multiplicity note under Options.{p_end}

{pstd}{ul:Scalars}{p_end}
{phang}{cmd:r(lambda)} weighted median penalty under averaging, selected
penalty under CV, or fixed grid value under {opt lambda()} (inf stored as 1e6);
{cmd:r(T0)} pretreatment periods; {cmd:r(T1)} posttreatment periods;
{cmd:r(N0)} donor count; {cmd:r(p_joint_max)}, {cmd:r(p_joint_mean)} joint
placebo p-values (with {opt inference} only).{p_end}
{phang}{cmd:r(realized_pooling)} realized weight pooling in percent, when
defined; {cmd:r(pooling_q25)} and {cmd:r(pooling_q75)} the middle 50% of
predictive mass on the pooling scale, when available.{p_end}

{pstd}{ul:Locals}{p_end}
{phang}{cmd:r(method)} method used; {cmd:r(outcomes)} the outcome varlist;
{cmd:r(pooling_grid)} per-fit
pooling percentages as a space-separated string aligned with
{cmd:r(lam_grid)}; {cmd:r(cv_warning)} fittability-guardrail caution text (empty string if not
triggered); {cmd:r(support_warning)} donor-support caution text (empty string
if not triggered); {cmd:r(engine_note)} non-empty only if numba was unavailable and
{cmd:ppsynth} fell back to the slower reference engine; {cmd:r(cmd)} always
"ppsynth".{p_end}

{title:Examples}

{pstd}The German reunification application of the paper (data included with
the package as {cmd:germany_panel.dta}; five outcomes, treated unit 8,
first treated year 1990). The data extend through 2004. For Table 2, keep
all pretreatment observations and end the sample in 1996:{p_end}

{phang2}{cmd:. use germany_panel.dta, clear}{p_end}
{phang2}{cmd:. keep if year <= 1996}{p_end}
{phang2}{cmd:. ppsynth proprights money inttrade regulation csh_g, trunit(8) trperiod(1990) id(id) time(year)}{p_end}

{pstd}The command below runs placebo inference through 1996. Expect 16.1%
realized pooling and a property rights rank of 2 out of 21 (p = 0.095).
Using the full panel through 2004 instead gives a rank of 9 out of 21
(p = 0.429).{p_end}

{phang2}{cmd:. ppsynth proprights money inttrade regulation csh_g, trunit(8) trperiod(1990) id(id) time(year) inference effects fig}{p_end}

{pstd}The synth/synth_runner presentation (treatment line at the first
treated year, strict p-value convention with p = 0.00 achievable):{p_end}

{phang2}{cmd:. ppsynth proprights money inttrade regulation csh_g, trunit(8) trperiod(1990) id(id) time(year) inference effects fig likesynth}{p_end}

{pstd}Everything above, with every graph also saved to disk for a
replication script (writes germ_mass.gph, germ_paths.gph, and
germ_gaps.gph to the working directory):{p_end}

{phang2}{cmd:. ppsynth proprights money inttrade regulation csh_g, trunit(8) trperiod(1990) id(id) time(year) inference effects saving(germ)}{p_end}

{pstd}Note for interactive use: paste each command as ONE line; the
{cmd:///} continuation works only inside do-files.{p_end}

{title:Reference}

{pstd}Grier, Kevin B. 2026. "Meet Me in the Middle: Partial Pooling for
Synthetic Control with Multiple Outcomes." Working paper, Texas Tech University.{p_end}

{pstd}{browse "https://github.com/angusgrier/PPSYNTH":Software and examples}
{hline 2} {browse "https://CRAN.R-project.org/package=ppsynth":R package on CRAN}.{p_end}

{pstd}Sun, L., E. Ben-Michael, and A. Feller. 2025. "Using Multiple Outcomes
to Improve the Synthetic Control Method." Review of Economics and
Statistics.{p_end}

{pstd}Phipson, B., and G. K. Smyth. 2010. "Permutation P-values Should Never
Be Zero." Statistical Applications in Genetics and Molecular Biology 9(1).{p_end}
