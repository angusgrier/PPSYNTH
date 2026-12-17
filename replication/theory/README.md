# Figures 1 and 2 and the calculations in Appendix C

Use Python 3.10 or later. Run the commands below from this directory.
The proof checks use only the standard library. Keep assertions enabled
(no `-O` or `PYTHONOPTIMIZE`). The figures and numerical comparisons also
require NumPy, SciPy and Matplotlib:

```sh
python -m pip install numpy scipy matplotlib
```

## Examples and figures

| In the paper | Command | Output |
| --- | --- | --- |
| Figure 1 | `python draw_pooling.py` | Pooling diagram, `figure1_partial_pooling_family` |
| Appendix C.3 | `python block_example.py` | Prints the share retained and all three risks. Checks the formula by averaging over the four possible pairs of errors. |
| Figure 2 and the table in C.4 | `python calculate_risk.py` | `risk.csv`, the figure `risk`, and the six rows of `comparison.csv` |
| Table C.2 | `python small_K/compare_risks.py` | Prints the crossings and gains for all four cases. Use the pair of crossings nearest to one. |
| Figure C.1 | `python small_K/plot_gains.py` | `gains.csv` and the figure `gains` |

The figure scripts write PDF and PNG files in the working directory.
They use Cormorant Garamond if installed, otherwise DejaVu Serif.

The table in C.4 reports adjusted limiting risk. The percentages in the
figures include the cost of estimating the average weights, 1/(K − 1).
For 20 donors and four outcomes, the gain at r = 1 is 34.4%. These
percentages concern mean squared prediction error for the untreated
means. Section 4 reports RMSE for estimated treatment effects.

## Bounds in Corollaries 1 and 2 and Table C.1

```sh
python verify_grid.py
python verify_endpoint_risk.py
python small_K/verify_shape.py
python small_K/verify_anchors.py
```

The first two commands verify the bounds for 20 donors and four outcomes.
The comparison with the best fixed penalty gives the interval [0.28, 13.86].
Comparing directly with separate and common weights gives [0.10, 200].
Optional: `python verify_endpoint_risk.py --numbers` adds numerical
examples using NumPy and SciPy.

The last two commands check the remaining three rows of Table C.1:
the shape restrictions and the twelve bounds at specific values of r
in Appendix C.6. The case with nine donors and two outcomes uses the
dimensions of the Quebec study, not its data. The checks use rational
interval bounds. Table C.2 and the figures use numerical integration.
