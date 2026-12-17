# Appendix F: placebo inference

From the repository root, print the archived results with Python and NumPy:

```sh
python replication/inference/validate.py
```

[`reported_rates.csv`](reported_rates.csv) transcribes the complete entries in the
July 8, 2026 simulation summary. The original per-panel files were not in the
archive. Blank cells indicate missing or incomplete entries in that summary.
The command above reads the summary; it does not reestimate the models.

At the 5% level, the joint mean rejected in 33.4% of panels when the treatment
affected all four outcomes. The strongest individual test rejected in 17.8%.
When only the first outcome changed, its individual test rejected in 45.2%
of panels. The joint maximum rejected in 25.4% and the joint mean in 17.0%.

## Reestimate from the original seeds

Install NumPy and Numba. The following run requires 42,000 fits, each including
leave one out prediction. Allow several hours or more. Adjust the number of
workers to suit your machine.

```sh
python replication/inference/validate.py --rerun --jobs 4
```

The script writes six p-values per panel in batches of 25 in `output/` next to
the script, then calculates `output/rejection_rates.csv`. Running the same command
resumes completed batches. Use a fresh output directory if you change the code,
seeds or software version. The archived CSV stays separate from the new results.

Each panel has 21 units, 15 pretreatment dates, 8 posttreatment dates and four
outcomes. Unlike the experiments in Section 4, all units have the same distribution
of factor loadings, so the treated unit and donors are exchangeable under the null.
For each panel, the script estimates the model for the treated unit and again for
each of the 20 placebo assignments. With 21 possible ranks, the null rejection
probability at level α is floor(21α)/21 in the absence of ties.

| Design | Panels | Effect on treated unit after treatment | First seed |
| --- | ---: | --- | ---: |
| null | 1,000 | None | 7,000,000 |
| spread | 500 | Half a pretreatment standard deviation for each outcome | 8,000,000 |
| single | 500 | One pretreatment standard deviation for the first outcome only | 9,000,000 |

Within a design, panel (i) uses the first seed plus (i), starting at zero.
Changing the number of workers leaves those seeds unchanged.
