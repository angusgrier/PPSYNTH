# Monte Carlo results

Run these commands in this directory with Python 3.10–3.13.

## Reproduce the results from the saved simulations

```sh
python -m pip install numpy matplotlib
python reproduce.py
```

The script reads `designs.csv`, writes Table 1 and new plots of Figures 3, 4 and E.1 to `output/`, and prints the comparisons in Section 4 and Appendix E. The figures display the numerical results with updated legends. Table 1 should give 21.7% on average and 98.6% at most for the less accurate endpoint relative to averaged partial pooling. Against the better endpoint, the average difference in the opposite direction is −0.011% and the largest loss is 4.59%.

Each row of [designs.csv](designs.csv) summarizes one design from the original simulation runs, with 1,000 replications per grid. The columns give:

- Design: number of pretreatment dates (`T0`), outcomes (`K`), factor correlation (`rho`), noise standard deviation (`sigma`), loading perturbation (`c`), donor structure correlation and starting seeds. Every design uses 20 donors and eight posttreatment dates.
- RMSE: separate, concatenated common, best fixed penalty (`oracle`), holdout cross validation (`cv`), leave one out averaging (`averaged`), and common weights estimated from the average outcome index (`index`, Appendix E.2). The oracle selects a single penalty for all replications of a design. The suffixed columns give the corresponding results on the 17 point grid.
- Averaging weights: mean weight at each of the ten penalties, in order from zero to infinity. These are weights on the fits, not on the donors.

The errors are mean posttreatment gaps divided by each treated outcome’s pretreatment standard deviation. RMSE is the square root of the mean squared error across outcomes and replications. The `_se` columns use the original plotting convention: the sample standard deviation of squared errors divided by the square root of their count and by twice the RMSE. This calculation pools outcomes and does not adjust for dependence across outcomes in a replication.

## Comparing grids

Both grids used the same 48 designs. The archived runs used the same draws in 42 designs. Six high noise designs used different starting seeds: `sigma=1.5`, either value of `rho`, and `c` equal to 0, 1 or 2.5. For those designs a difference in RMSE can reflect Monte Carlo variation as well as grid choice. Figure E.1 marks them separately. The median absolute percentage change was 0.202% across all 48 designs and 0.191% in the 42 with identical draws; the corresponding maxima were 2.626% and 0.403%. Each comparison with an endpoint or holdout cross validation uses the same draws within the grid.

## Rerun from the data generating process

Keep the repository structure intact: the simulation driver imports [fast_core.py](../../fast_core.py) from the repository root. It implements Appendix D.1 and uses the original simulation solver settings, including initialization of each omitted date and holdout fit from the full fit. The software for empirical applications uses longer iteration limits. Exact final digits may depend on numerical libraries.

```sh
python -m pip install numpy scipy numba matplotlib
python simulate.py --cell pq_T5_c0.00 --reps 2 --out demo.csv
```

The short example checks one design. For the full experiment run:

```sh
python simulate.py --workers 4 --out rerun.csv
python reproduce.py --input rerun.csv --out rerun_results
```

This runs 1,000 draws in each of 48 designs on both grids and can take considerable time. Each draw adds its index (starting at zero) to the design's starting seed. The default settings reproduce the archived seed schedules. To use the original ten point grid draws for **both** grids in every design, run:

```sh
python simulate.py --paired --workers 4 --out paired.csv
python reproduce.py --input paired.csv --out paired_results
```

The paired run is a new sensitivity check. Its six affected 17 point rows will differ from the archived results.
