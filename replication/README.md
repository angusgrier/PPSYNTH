# Replicating Meet Me in the Middle

[Paper, December 2026](../paper/Meet_Me_in_the_Middle.pdf) · [Software and installation](../INSTALL.md) · [Notes on the December draft](#notes-on-the-december-draft)

[Download the repository](https://github.com/angusgrier/PPSYNTH/archive/refs/heads/main.zip) and extract it. In a terminal, change to the folder containing `ppsynth_core.py`. Use Python 3.10–3.13. Neither Stata nor R is required for this run.

```sh
python -m pip install -r replication/requirements.txt
python replication/reproduce.py
```

This writes to `replication/output/`. It calculates the theory examples, rebuilds the figures, reads the 48 design summaries, and reconstructs the applications from the panel data and saved weights for every treated and placebo unit. It also computes the population dispersion check and prints the available validation rates. It **does not** run thousands of new Monte Carlo replications. The individual guides below give the commands for fresh estimation.

## What to read and run

| Paper | Quick run output | Code, data and full runs |
| --- | --- | --- |
| Figure 1, Figure 2 and Appendix C | `figure1_partial_pooling_family.pdf`, `risk.pdf`, `risk.csv`, `comparison.csv` and `gains.pdf` | [Theory, including proof checks and small numbers of outcomes](theory/README.md) |
| Table 1, Figures 3 and 4, Appendix E simulations | `table1.csv`, `figure3.png`, `figure4.png`, `figureE1.png` and printed comparisons | [48 designs, 1,000 replications each, both grids](simulations/README.md) |
| Table 2, Figure 5, Table E.1 | `saved/table2.csv`, `saved/figure5.pdf`, `saved/tableE1.csv` | [Three panels, donor weights, annual paths, gaps and placebo tests](applications/README.md) |
| Section 5C, dropping investment in Bolivia | `saved10/summary.csv` and the four `saved10/bolivia_*` folders | [LOO averaging and holdout cross validation](applications/README.md#quebec-and-bolivia) |
| Table D.1 | Printed means, medians and correlations | [Population weights](dispersion/README.md) |
| Appendix F | Printed rejection rates from the archived summary | [Simulation design, seeds and full rerun](inference/README.md) |

For the numerical proof checks see [Corollaries 1 and 2 and Table C.1](theory/README.md#bounds-in-corollaries-1-and-2-and-table-c1). The simulation and inference reruns require Numba in addition to the quick run requirements. The full inference exercise fits 21 units on each of 2,000 panels. Individual scripts write to their own directories unless given an output path.

## Checks on the results

- In Table 1, the less accurate of separate and common weights has 21.7% higher RMSE on average than the proposed estimator. Relative to the better of the two, the estimator's largest loss is 4.59%.
- In Table 2, property rights in Germany ranks 2/21, government spending in Quebec ranks 1/10, and income in Bolivia ranks 1/24.
- Dropping investment leaves Bolivia's income rank at 1/24 with LOO averaging. With holdout cross validation, the rank changes from 4/24 to 1/24.

## Notes on the December draft

**German reunification.** Table 2 and the placebo ranks in Table E.1 use 1990–96. The German mean gaps in Table E.1 use 1990–2004. The replication reports both means. Using the longer period for the placebo test changes the property rights rank from 2 to 9.

**Appendix E.1.** The 10 and 17 point grids use the same 48 designs. Contrary to the statement that all draws were paired, the original draws match in 42 designs. Six high noise designs used different seeds across grids. The reported maximum difference of 2.63% includes simulation noise. Among the 42 paired designs the largest difference is 0.40%. The [simulation guide](simulations/README.md) explains how to repeat the original comparison or use the same draws in every design. This distinction does not affect Table 1.

**Appendix E.2.** The 4.8% and 5.3% comparisons are for the baseline noise level with identical donor loadings and common factor paths. Over all 48 designs the smallest difference is 4.51%, in a high noise design. The averaged index never has lower RMSE than concatenation.

**Table D.1.** An independent solution of the population minimization reproduces all eight medians and six means to the printed precision. Two means differ by less than 0.0002. The [table notes](dispersion/README.md) show the differences. The ordering and both correlations are unchanged.

**Appendix F.** The original summary includes the power results cited in the text. Blank entries in the source summary are left blank. The full rerun regenerates the underlying panel results.
