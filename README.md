# ppsynth

**Partial pooling for synthetic control with multiple outcomes** · [R on CRAN](https://CRAN.R-project.org/package=ppsynth) · [Stata](#stata) · [Python](#python)

When a study examines several outcomes, should each outcome have its own synthetic control? Fitting each separately can pick up noise. Imposing the same donor weights on every outcome can erase genuine differences. `ppsynth` lets the data determine how much to pool. It fits a range of penalties, including separate and common weights, and averages the fits, giving more weight to those that predict omitted pretreatment observations better.

[Read the paper (PDF)](paper/Meet_Me_in_the_Middle.pdf) · [Quick start (PDF)](ppsynth_quickstart.pdf) · [Installation help](INSTALL.md) · [Replicate the paper](replication/README.md)

## Try it with German reunification

The example uses 20 donor countries and five outcomes. In all three languages, the pretreatment years are 1970–89 and the effect window for Table 2 is 1990–96. Expect **16.1% realized pooling**. With placebo inference, Germany ranks second of 21 for property rights (p = 0.095).

### R

[Install from CRAN](https://CRAN.R-project.org/package=ppsynth). The package includes the data. No GitHub download or Python installation is needed.

```r
install.packages("ppsynth")
library(ppsynth)
data(germany_panel)
outcomes <- c("proprights", "money", "inttrade", "regulation", "csh_g")
fit <- ppsynth(subset(germany_panel, year <= 1996), outcomes = outcomes,
              id = "id", time = "year", trunit = 8, trperiod = 1990)
fit
```

[Manual](https://cran.r-project.org/web/packages/ppsynth/ppsynth.pdf) · [Vignette](https://cran.r-project.org/web/packages/ppsynth/vignettes/ppsynth.html) · [R example with inference](replication/applications/germany.R)

### Stata

[Download the ZIP](https://github.com/angusgrier/PPSYNTH/archive/refs/heads/main.zip), extract it and change to the directory containing `ppsynth.ado`. Use Stata 16 or later with Python integration. Save any open dataset before running the example.

```stata
ppsynth_setup
do ppsynth_example.do
```

To include the placebo tests, use `do ppsynth_example.do inference`. For the full syntax, type `help ppsynth`. The placebo loop refits the estimator for each unit and can take several minutes.

### Python

From the extracted folder, install NumPy and pandas. The example uses pandas to read the included Stata data. Installing Numba and SciPy enables the faster engine.

```sh
python -m pip install numpy pandas scipy numba
python replication/applications/germany.py
```

Add `--inference` for the placebo tests. The [example](replication/applications/germany.py) shows how to pass outcome vectors and donor matrices to `fit_ppsynth`. The reference engine, `ppsynth_core.py`, only requires NumPy.

## Replication

The [replication guide](replication/README.md) maps the tables and figures to scripts and data. Start with `python replication/reproduce.py` after installing the [replication requirements](replication/requirements.txt). The quick run uses saved estimates and simulation summaries. The guide also explains how to refit the applications and rerun the simulations.

| Application | Outcomes | Realized pooling |
| --- | ---: | ---: |
| German reunification | 5 | 16.1% |
| Election of the Parti Québécois | 2 | 79.6% |
| Bolivia under Evo Morales | 4 | 18.8% |

**December draft notes:** [Replication details and corrections](replication/README.md#notes-on-the-december-draft) cover Germany's two reporting windows, different seeds in six grid comparisons, and the population dispersion check.

## Citation

Kevin B. Grier (2026). [*Meet Me in the Middle: Partial Pooling for Synthetic Control with Multiple Outcomes*](paper/Meet_Me_in_the_Middle.pdf). Working paper, Texas Tech University, December.

The [earlier SSRN draft](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=7149398) and the original R package documentation use the title *Correlated Weights*. For the R package, see [doi:10.32614/CRAN.package.ppsynth](https://doi.org/10.32614/CRAN.package.ppsynth).

[Version history](CHANGELOG.md) · [Report a problem](https://github.com/angusgrier/PPSYNTH/issues) · [MIT license for the software](LICENSE). The paper and source datasets retain their own terms.
