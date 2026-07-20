# ppsynth — Partial pooling for synthetic control with multiple outcomes

Stata and Python implementations of the estimator in Grier (2026),
"Correlated Weights: Partial Pooling for Synthetic Control with Multiple
Outcomes" (working paper: [SSRN-URL]; PDF: `correlated_weights_wp.pdf`
in this repository).

A study that applies the synthetic control method to several outcomes
faces a choice: fit each outcome its own donor weights, or impose one
common set on all of them. `ppsynth` makes the middle available. Each
outcome gets its own weights, their dispersion around a common centroid
is penalized, no single penalty is ever selected (the estimator
aggregates over a grid by leave-one-out exponential weighting), and the
resulting mass profile reports how much pooling the data support. One
command returns the per-outcome effects, the weights, the mass profile,
and whole-pipeline placebo p-values.

## Install (Stata)

1. Download this repository (green Code button, Download ZIP) and unzip.
   Everything ships in one flat folder, which is exactly what Stata
   wants; keep it that way.
2. In Stata, `cd` into that folder (or put it on your adopath).
3. Run once:  `ppsynth_setup`
   This checks the Stata-Python binding, installs the numerical
   dependencies, self-tests both engines, and warms the numba cache.
4. Try it:  `do ppsynth_example.do`  (uses `germany_panel.dta`, included).

Requires Stata 16+ with Python integration configured (Python
3.10-3.13). `ppsynth_setup` diagnoses and repairs the common binding
problems, including obsolete system-Python bindings, and prints exact
instructions when it cannot repair automatically.

## Install (Python only)

`ppsynth_core.py` (reference, pure NumPy) and
`ppsynth_fast.py` (numba, ~30x faster, identical results to
3e-5 on fitted mass) are importable directly:

```python
from ppsynth_core import fit_ppsynth
fit = fit_ppsynth(Y_treated, Y_donors, T0=20, method="aggregate")
```

## Quick start (Stata)

```stata
ppsynth outcome1 outcome2 outcome3, trunit(#) trperiod(#) ///
    id(id) time(year) inference
```

Output: per-outcome effects on the original scale, the aggregated
weights, the mass profile over the pooling grid (the data's verdict on
how much the outcomes share donor structure), and per-outcome + joint
placebo p-values. `help ppsynth` documents every option, including
`method(cv)` for the cross-validation companion, `saving()` for graphs,
and the fittability guardrail.

## If Stata appears frozen during inference

The placebo loop reruns the entire pipeline for every unit and blocks
Stata's interface for its full duration (typically 1-5 minutes; macOS
shows a spinning beachball, Windows shows "not responding" and offers
to kill the program — on Windows, all output appears only when the run
completes). **This is normal. The computation is proceeding. Do not
close Stata; the command returns on its own.** Details: `help ppsynth`,
Troubleshooting.

## Versions

- ppsynth 2.5.1 (2026-07-18): current. Stata front end + numba engine
  with pure-NumPy fallback, exact corner solutions, aggregation
  default, whole-pipeline placebo inference, fittability guardrail.
- Version history and design rationale: Appendix B of the paper.

## Citing

If you use ppsynth, please cite the working paper (CITATION.cff has
the metadata; a BibTeX entry is in the paper PDF's first-page footnote).

## License

MIT. See LICENSE.
