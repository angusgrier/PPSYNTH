# Germany, Quebec and Bolivia

Run these commands from the repository root. The first two scripts recalculate
the paths, effects and placebo statistics from the panels and saved donor
weights. The third assembles Table 2, Table E.1 and Figure 5.

```sh
python -m pip install numpy pandas matplotlib
python replication/applications/replicate.py --from-saved
python replication/applications/replicate.py --from-saved --refined
python replication/applications/tables.py
```

The files `reference10.npz` and `reference17.npz` contain numerical arrays:
the donor weights for the treated unit and every placebo, the treated unit's
separate weights and the averaging weights (or the holdout selection indicator).
The ten penalty estimates for Bolivia and Quebec come from the original study
files, with Quebec's separate fit recalculated. The German fits and all three
refined grid fits were recomputed for this release using the Python estimator
with the solver in the R package. The German fit on the default grid agrees
with the R package's reference results.

## Refit from the panels

```sh
python -m pip install scipy numba
python replication/applications/replicate.py
python replication/applications/replicate.py --refined
python replication/applications/tables.py --refit
```

Without `--from-saved`, the first run estimates all six specifications and
every placebo using the ten penalties. The second reruns the three main
specifications, inserting seven geometric midpoints between the positive
finite penalties. The default grid uses the fast engine when installed.
The refined grid uses the NumPy reference engine and can take hours.
To calculate the scaled change in Table E.1, the last script divides the
absolute change in each mean effect by its default grid pretreatment RMSPE.

## Germany: two windows

The [German panel](../../germany_panel.dta) is from Geloso, Grier and Muhoza
(2026). The donor pool consists of 20 OECD countries. The outcome names
are property rights, sound money, freedom to trade, regulation and government
consumption, in that order. Treatment begins in 1990.

- Table 2 and the ranks in Table E.1 use **1990–96**. The property rights
  RMSPE ratio is 4.28, with rank 2/21 (p = 0.095). The joint mean ranks
  4/21 and the joint maximum 8/21.
- The effects in Table E.1 are mean gaps over **1990–2004**. The effects
  files report both windows. Extending the ranking window to 2004 would
  put property rights at 9/21 (p = 0.429). The preperiod fit and 16.1%
  realized pooling do not change.

To run Table 2 for Germany alone use [Stata](../../ppsynth_example.do),
[R](germany.R), or `python replication/applications/germany.py --inference`.

## Where to look

The combined results are in `output/saved` or `output/grid`. Individual
results go to `output/saved10`, `output/saved17`, `output/grid10` or
`output/grid17` beside the scripts. Use `--output PATH` to change the parent
directory. Each run writes a `summary.csv` and a directory per specification
containing annual paths, gap plots, mean effects, fit diagnostics, donor
weights, weights on each penalty, unit statistics and p-values. For each
placebo, the original treated unit joins the donor pool. The rank includes
ties. The p-value is the rank divided by the number of units. Joint tests
standardize each outcome's RMSPE ratio across units before taking the
mean or maximum.

## Quebec and Bolivia

| Specification | Pooling | Income gap as % of mean synthetic income | Income rank |
|---|---:|---:|---:|
| Quebec | 79.6% | −0.02% | 4/10 |
| Bolivia, LOO averaging | 18.8% | −18.0% | 1/24 |
| Bolivia, LOO averaging without investment | 16.2% | −18.7% | 1/24 |
| Bolivia, holdout CV | 71.9% | −21.7% | 4/24 |
| Bolivia, holdout CV without investment | 40.4% | −20.5% | 1/24 |

For Quebec, government spending ranks first. For Bolivia, dropping investment
changes only the outcome list. Holdout CV uses 2000–05 to select a penalty,
then refits on 1980–2005. Its income RMSPE before treatment falls from
201.84 to 70.71 when investment is excluded, a 65% reduction.

## Data

Both CSVs contain the analysis samples from the author's research files.
The first unit is treated. The remaining units are the donors, in the
order used for estimation. Source data retain their original terms of use.

- **Quebec:** Geloso and Grier (2022), “Love on the Rocks: The Causal Effects
  of Separatist Governments in Quebec,” *European Journal of Political Economy*
  71, 102088. Ten provinces, 1961–76 before treatment and 1977–85 after.
  Adapted from Statistics Canada, CANSIM, 1961–85, via the authors' workbook.
  This does not constitute an endorsement by Statistics Canada of this product.
  Real GDP per person (`rgdppc`) is nominal GDP in millions times 1,000,000,
  divided by population, times 100 divided by the national GDP deflator
  (1926 = 100). `govshare` is current provincial spending divided by GDP.
  CANSIM tables: 384-0015 and 384-0002 (GDP), 383-0027 (deflator), 051-0026
  and 051-0001 (population), 384-0023 and 384-0004 (spending). See the
  [Statistics Canada Open Licence](https://www.statcan.gc.ca/en/reference/licence).
- **Bolivia:** Absher, Grier and Grier (2020), “The Economic Consequences of
  Durable Left-Populist Regimes in Latin America,” *Journal of Economic
  Behavior and Organization* 177, 787–817. Bolivia and 23 donors, 1980–2005
  before treatment and 2006–14 after. The panel uses the
  [Penn World Table](https://www.rug.nl/ggdc/productivity/pwt/) for real
  GDP per capita (`rgdpe / pop`), investment share (`csh_i`) and human
  capital (`hc`), and [World Development Indicators](https://data.worldbank.org/indicator/SP.DYN.IMRT.IN)
  for infant mortality per 1,000 live births (`infmort`, UN Inter-agency
  Group for Child Mortality Estimation, via the World Bank). Investment and
  human capital are the additional outcomes in the present paper. For the
  Penn World Table, see Feenstra, Inklaar and Timmer (2015), “The Next
  Generation of the Penn World Table,” *American Economic Review* 105(10),
  3150–3182. The source series were selected and combined, with income
  expressed per person. See [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
