{smcl}
{* *! version 2.2.0 07jul2026}{...}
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

{p 4 6 2}{varlist} contains two or more outcome variables (K >= 2) in a long
panel. Requires Stata 16+ with Python (numpy, scipy, and numba installed) and
{cmd:ppsynth_fast.py}, {cmd:fast_core.py}, and {cmd:ppsynth_core.py} on the
adopath (same folder as the ado-file is fine). {cmd:ppsynth} runs on the
numba-compiled engine by default; if numba is unavailable it falls back
automatically to a pure-Python reference engine, which returns identical
results and is substantially slower, especially with {opt inference}. Run {help ppsynth_setup} once to
check the environment, install missing packages, and warm numba's JIT cache.

{title:Description}

{pstd}
{cmd:ppsynth} estimates synthetic-control weights for multiple outcomes with
partial pooling: each outcome gets its own simplex weight vector, shrunk toward
a common centroid (the cross-outcome mean weight vector) by a fusion penalty of
strength lambda. lambda = 0 reproduces separate per-outcome SCM; lambda = inf
reproduces common (concatenated) weights as in Sun, Ben-Michael and Feller
(REStat 2025). Both corners are computed exactly; interior values on the grid
{cmd:0 .01 .03 .1 .3 1 3 10 30 inf} are computed by block-coordinate descent,
warm-started along the grid.

{pstd}
Two tuning methods, selected by {opt method()}:

{phang2}{cmd:method(aggregate)} (the default) -- exponentially weighted
average over the lambda-grid "experts," each scored by leave-one-out
prediction on the pre-period. The reported weights are the mass-weighted
average of expert weights, a convex combination and hence itself on the
simplex. This is the paper's primary/recommended estimator; it carries a
pathwise regret guarantee relative to every expert on the grid, including
both corners. The aggregation mass over the grid, available with
{opt massprofile}, reports relative leave-one-out predictive support across
penalty strengths. The default display instead reports the final
estimator's realized weight pooling and the middle 50% of predictive mass
on the realized-pooling scale.{p_end}

{phang2}{cmd:method(cv)} -- leave-future-out cross-validation selects a
single lambda from the grid (holdout periods specified by {opt holdout()},
default max(2, T0/4)). This is a companion/diagnostic, not the primary
estimator: its loss is summed across outcomes with no down-weighting, so a
single poorly-fitting outcome can dominate the selection (see the
fittability guardrail below, and Sec 5.3 of the working paper for a worked
example).{p_end}

{pstd}
{opt lambda(#)} overrides both of the above and fixes lambda directly (pass
{cmd:inf} for the common-weights corner).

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

{phang2}{cmd:convention(phipson_smyth)} (the default) -- p = (1 + the count of placebo ratios at or above the treated ratio) / (N0+1). Always valid (Phipson & Smyth 2010); minimum attainable value is 1/(N0+1).{p_end}

{phang2}{cmd:convention(strict)} -- p = (the count of placebo ratios strictly above the treated ratio) / (N0+1), the synth-style strict-exceedance count. Can be exactly zero and is anti-conservative; provided for comparability with legacy synth output, not recommended as the primary reported number.{p_end}

{title:Options}

{phang}
{opt massprofile} prints the aggregation mass profile: the lambda grid, each
expert's realized pooling percentage, and its aggregation mass, with a note
on the panel-specificity of the lambda-to-pooling translation. Before 2.6.0
this table was part of the default display.


{phang}{opt trunit(#)} value of {it:id} identifying the treated unit (required).

{phang}{opt trperiod(#)} first post-treatment value of {it:time} (required).

{phang}{opt id(varname)} numeric panel-unit identifier (required).

{phang}{opt time(varname)} numeric time variable (required).

{phang}{opt method(string)} {cmd:aggregate} (default) or {cmd:cv}; see
Description.

{phang}{opt lambda(#)} fix the pooling strength instead of tuning it; pass
{cmd:inf} (or {cmd:.}) for the common-weights corner. Overrides
{opt method()}.

{phang}{opt holdout(#)} pre-periods held out for leave-future-out scoring
under {opt method(cv)} (default: max(2, T0/4)). Has no effect under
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
panel per outcome, vertical line at the first treated period); and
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
{opt effects} option and in {cmd:r(att)}.

{pstd}
The default display leads with two lines. {it:Realized weight pooling} is
what the final estimator did to the weights: the percent reduction in weight
dispersion relative to separate fitting,
100 (1 - sqrt{V(Gamma-hat)/V(Gamma-hat(0))}). {it:Middle 50% of predictive
mass} is the range of pooling strengths over which the central half of the
aggregation mass lies, computed on the grid atoms with a first-crossing
convention and no interpolation. The two summaries need not coincide: the first is
calculated from the final averaged weight vectors, while the second
summarizes the candidate experts receiving predictive mass.

{pstd}
The pooling delivered by a given lambda is panel-specific. Lambda enters the
objective only relative to how firmly the pre-treatment fit pins down each
outcome's donor weights, so the same lambda can deliver very different
amounts of pooling in different panels. Lambda therefore remains the
estimator's internal coordinate, and results are reported on the pooling
scale. The {opt massprofile} option prints the full translation for the
panel at hand: the lambda grid, each expert's realized pooling percent, and
its share of aggregation mass in percent, headed by the mass-weighted median
lambda (the grid value at which cumulative aggregation mass reaches one
half; also in {cmd:r(lambda)}).

{title:Reading the mass profile}

{pstd}The {opt massprofile} option reports the aggregation weights over
the fixed lambda grid (also in {cmd:r(agg_mass)}). These weights measure
relative leave-one-out predictive support for the candidate penalty
strengths. A concentrated profile indicates that a narrow part of the
penalty path predicts best; a diffuse profile indicates that several
penalty strengths predict similarly. Because the mapping from lambda to
realized pooling is panel-specific, profile location should not itself be
interpreted as an amount of pooling. Use realized weight pooling and the
middle-50% range in the default output for that purpose. The profile is a
diagnostic of the estimation sample, not a test statistic; inference comes
from {opt inference}.{p_end}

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
{phang}{cmd:r(gamma_common)}{space 1}centroid weights (cross-outcome mean
per donor).{p_end}
{phang}{cmd:r(tau)}{space 10}ATT per outcome, original scale.{p_end}
{phang}{cmd:r(pre_rmspe)}{space 3}pre-period RMSPE per outcome, original
scale.{p_end}
{phang}{cmd:r(lam_grid)}{space 4}the lambda grid used (inf stored as 1e6).{p_end}
{phang}{cmd:r(agg_mass)}{space 5}expert mass over the grid; present only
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
{phang}{cmd:r(lambda)} effective/selected lambda (inf stored as 1e6);
{cmd:r(T0)} pre-periods; {cmd:r(T1)} post-periods; {cmd:r(N0)} donor count;
{cmd:r(p_joint_max)}, {cmd:r(p_joint_mean)} joint placebo p-values (with
{opt inference} only).{p_end}

{pstd}{ul:Locals}{p_end}
{phang}{cmd:r(method)} method used; {cmd:r(outcomes)} the outcome varlist;
{cmd:r(realized_pooling)} realized weight pooling of the final estimator, in
percent; {cmd:r(pooling_q25)} and {cmd:r(pooling_q75)} the middle 50% of
predictive mass on the pooling scale; {cmd:r(pooling_grid)} per-expert
pooling percentages as a space-separated string aligned with
{cmd:r(lam_grid)}; {cmd:r(cv_warning)} fittability-guardrail caution text (empty string if not
triggered); {cmd:r(support_warning)} donor-support caution text (empty string
if not triggered); {cmd:r(engine_note)} non-empty only if numba was unavailable and
{cmd:ppsynth} fell back to the slower reference engine; {cmd:r(cmd)} always
"ppsynth".{p_end}

{title:Examples}

{pstd}The German reunification application of the paper (data included with
the package as {cmd:germany_panel.dta}; five outcomes, treated unit 8,
first treated year 1990):{p_end}

{phang2}{cmd:. use germany_panel.dta, clear}{p_end}
{phang2}{cmd:. ppsynth proprights money inttrade regulation csh_g, trunit(8) trperiod(1990) id(id) time(year)}{p_end}

{pstd}Whole-pipeline placebo inference with figures and per-period
tables:{p_end}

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

{pstd}Working paper: Grier, K. B. "Correlated Weights: Partial Pooling for
Synthetic Control with Multiple Outcomes." Texas Tech University.{p_end}

{pstd}Sun, L., E. Ben-Michael, and A. Feller. 2025. "Using Multiple Outcomes
to Improve the Synthetic Control Method." Review of Economics and
Statistics.{p_end}

{pstd}Phipson, B., and G. K. Smyth. 2010. "Permutation P-values Should Never
Be Zero." Statistical Applications in Genetics and Molecular Biology 9(1).{p_end}
