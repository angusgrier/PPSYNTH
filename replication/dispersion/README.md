# Table D.1: dispersion of population weights

From the repository root, run:

```sh
python replication/dispersion/dispersion.py
```

This requires only NumPy. The default uses 15 pretreatment dates and 1,000
replications at each of eight levels of donor resemblance. Add `--all` to
repeat the ordering check at 5, 8 and 30 dates. This diagnostic uses all
eight levels even at 5 dates; the main RMSE experiment uses four there.

The script uses the baseline simulation seeds and draw order. It holds the
loadings and factor paths fixed and averages over the transitory errors.
For one outcome, write `y` and `X` for the treated and donor signals before
adding noise. The expected pretreatment loss is

```text
||y - Xw||² / T0 + 0.25 (1 + ||w||²).
```

The minimization imposes nonnegative weights summing to one. The script
checks optimality for every fit, including whether any donor with zero
weight should reenter. It then sums squared deviations from each donor’s
average weight across the four outcomes.

**Comparison with the December 2026 draft.** This is an independent
implementation of the population calculation. All eight medians and the
first six means match Table D.1 at the displayed precision. The last two
means differ slightly:

| Donor correlation | Table D.1 | This calculation |
| ---: | ---: | ---: |
| 0.232 | 0.39377 | 0.39368 |
| 0.098 | 0.54644 | 0.54626 |

The original population solver was unavailable. Both series increase at
every step as donor correlation falls. The correlations of donor resemblance
with mean dispersion match the paper: Spearman −1.000 and Pearson −0.976.
