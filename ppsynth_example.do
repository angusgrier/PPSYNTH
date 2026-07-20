* ppsynth_example.do — worked example: German reunification (Section 5A of
* the paper). Five outcomes for 21 OECD countries, 1970-2004. Germany is
* treated at reunification (first treated year 1990), giving T0 = 20
* pre-treatment years and 15 post years. Outcomes are four subcomponents of
* the historical index of economic liberty (property rights, sound money,
* freedom to trade, regulation) plus the government consumption share.
*
* Requires: germany_panel.dta in the working directory (ships with the
* package) and a completed ppsynth_setup run.
*
* For a 30-second smoke test with no data file, see ppsynth_quicktest.do.

clear all
use germany_panel.dta

* ---- 1. The main fit: aggregation over the lambda grid (the default) ----
ppsynth proprights money inttrade regulation csh_g, ///
    trunit(8) trperiod(1990) id(id) time(year)

* What to expect. The mass profile r(agg_mass) over the 10-point lambda
* grid is an interior hump:
*
*   0.119  0.126  0.129  0.140  0.157  0.163  0.133  0.033  0.001  0.000
*
* Mass peaks at intermediate lambda and the two heaviest-pooling experts
* are annihilated (0.001 and zero). The data reject common weights but do
* not endorse fully separate fits either. This is the "correlated but not
* identical" verdict discussed in the paper.

matrix list r(agg_mass)

* ---- 2. Per-outcome donor weights ----
* Each outcome gets its own weight vector, mildly disciplined toward the
* common centroid. Checkable landmarks (weights rounded to 0.01):
*   property rights : Australia 0.34, Ireland 0.26, Sweden 0.25
*   sound money     : Switzerland 0.34, Netherlands 0.27, Austria 0.23
*   freedom to trade: United States 0.90 (no other donor matches the
*                     German level)
matrix list r(gamma)

* ---- 3. Effects ----
matrix list r(tau)

* ---- 4. Gap figure (optional) ----
* The vertical treatment line is drawn at the last pre-treatment year
* (1989). For the synth/synth_runner presentation (line at 1990, strict
* p-value convention with p = 0.00 achievable), add -likesynth-.
* ppsynth proprights money inttrade regulation csh_g, ///
*     trunit(8) trperiod(1990) id(id) time(year) fig

* ---- 4b. Per-period tables (optional) ----
* -effects- prints the year-by-year effects; with -inference- it also
* prints per-period placebo p-values (descriptive; see help ppsynth).
* ppsynth proprights money inttrade regulation csh_g, ///
*     trunit(8) trperiod(1990) id(id) time(year) inference effects

* ---- 5. Whole-pipeline placebo inference (optional; takes a few minutes) ----
* Reruns the ENTIRE pipeline, aggregation included, for each of the 20
* donors treated as a placebo. Expect property rights to rank second of
* twenty-one units. Joint p-values are reported under the Phipson-Smyth
* convention (valid floor 1/21 = 0.048).
* ppsynth proprights money inttrade regulation csh_g, ///
*     trunit(8) trperiod(1990) id(id) time(year) inference
*
* NOTE (v2.5.1): while the placebo loop runs, Stata's window may look
* frozen (macOS beachball / Windows "not responding"). The command now
* prints a warning before the loop and an elapsed-time line after; do not
* close Stata. Add saving(germ) to also write every graph to disk as
* germ_mass.gph, germ_paths.gph, germ_gaps.gph (saving implies fig),
* which is the one-click-replication pattern.

display "ppsynth_example.do complete"
