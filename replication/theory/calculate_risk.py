"""Reproduce Figure 2 and the table in Appendix C.4 of Meet Me in the Middle.

Usage: python3 calculate_risk.py (NumPy, SciPy, Matplotlib).
Run from the directory where the output files should be written.
The supplied artwork uses Cormorant Garamond; without it DejaVu Serif is used.

These are numerical examples, not the certificates for either corollary.
D excludes the contribution common to all fits. The percentage reduction in
the leading term of expected squared error for untreated means includes it.
"""
import numpy as np
from scipy.stats import ncx2
from scipy.special import roots_legendre
import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager


K, J, g = 4, 20, 1
p = (K - 1) * (J - 1)
base = (J - 1) / p
grid = np.array([0, .01, .03, .1, .3, 1., 3., 10., 30., np.inf])
u = 1. - g / (g + grid)


def best_fixed(r):
    """Smallest adjusted risk among the ten fixed penalties."""
    return np.min((1 - u)**2 + np.asarray(r)[..., None] * u**2, axis=-1)


def by_stein(r, n=180):
    """Adjusted risk D from Stein's identity, including the covariance term."""
    z, wt = roots_legendre(n)
    m = p * np.atleast_1d(r)[:, None]
    d = 16 * np.sqrt(2 * (p + 2*m))
    a = np.maximum(0., p + m - d)
    b = (p + m + d - a)/2
    x = a + b * (z + 1)
    e = np.exp((p*u - .5*x[..., None]*u**2)/K)
    pi = e/e.sum(axis=-1, keepdims=True)
    q = pi @ u
    kap = pi @ (u**3) - q * (pi @ (u**2))
    f = x/p * (q*q + 2*kap/K) - 2*q
    return 1. + (f*ncx2.pdf(x, p, m)*wt*b).sum(axis=1)


def direct(r, n=220):
    """Check using E[Z' theta a(X)] = ||theta||^2 E[a(Y)] in Appendix C.4.
    Here X = Z'Z, and Y has two more degrees of freedom than X but the
    same noncentrality. Use different integration limits and quadrature nodes.
    """
    z, wt = roots_legendre(n)
    m = p * np.atleast_1d(r)[:, None]
    d = 14 * np.sqrt(2 * (p + 2 + 2*m))
    left = np.maximum(0., p + m - d)
    half = (p + m + 2 + d - left)/2
    x = left + half * (1 + z)
    e = np.exp((p*u - .5*x[..., None]*u**2)/K)
    q = (e @ u)/e.sum(axis=2)
    f = (x*q**2 - 2*x*q) * ncx2.pdf(x, p, m) + 2*m*q*ncx2.pdf(x, p+2, m)
    return 1. + (f*wt*half).sum(axis=1)/p


def calculate():
    # Equal linear spacing within each panel; both panels include r=1.
    r = np.r_[np.linspace(0, 1, 201), np.linspace(1, 10, 901)[1:]]
    D = by_stein(r)
    discrepancy = np.max(abs(D - direct(r)))
    print("Maximum absolute difference between the two calculations of D:", discrepancy)
    if discrepancy > 1.e-9:
        raise ArithmeticError("Numerical integrations disagree")
    best = best_fixed(r)
    benchmark = np.minimum(1., r)
    gain = 100 * (benchmark - D) / (base + benchmark)
    table = np.column_stack([r, D, best+.059, benchmark, best, base+D, base+benchmark, gain])
    header = ("B_over_N,LOO_average,Corollary_1_bound,Better_endpoint,Best_fixed,"
              "LOO_including_common_error,Better_endpoint_including_common_error,"
              "Percent_reduction_vs_better_endpoint")
    np.savetxt("risk.csv", table, delimiter=",", fmt="%.10f", header=header, comments="")
    for x in (0, .1, .5, 1, 2, 4, 10):
        print(f"r = {x:g}, percent reduction = {np.interp(x, r, gain):.6f}")

    # The Appendix C.4 table reports D, not the percent change in Figure 2.
    sample = np.array([1., 4., 5., 6., 10., 16.])
    fixed = best_fixed(sample)
    estimate = by_stein(sample)
    if np.max(abs(estimate - direct(sample))) > 1e-9:
        raise ArithmeticError("Table integrations disagree")
    values = np.column_stack([sample, np.ones_like(sample), sample, (1+sample)/4,
                              fixed, estimate, fixed+.059])
    np.savetxt("comparison.csv", values, delimiter=",", comments="", fmt=["%d"]+["%.10f"]*6,
               header="r,Separate,Common,Half_pooling,Best_fixed,LOO_average,Upper_bound")
    return r, gain


def plot(r, gain):
    font = "Cormorant Garamond"
    try:
        font_manager.findfont(font, fallback_to_default=False)
    except ValueError:
        font = "DejaVu Serif"
    mpl.rcParams.update({
        "font.family": font, "font.size": 11, "pdf.fonttype": 42,
        "axes.linewidth": .6, "axes.edgecolor": "#727c80", "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False, "text.color": "#182428",
        "xtick.color": "#202a2e", "ytick.color": "#202a2e", "axes.labelcolor": "#182428",
        "xtick.major.size": 3, "ytick.major.size": 0, "lines.solid_capstyle": "round"
    })
    navy = "#00596b"
    fig = plt.figure(figsize=(6.56, 3.22))
    left = fig.add_axes([.099, .222, .390, .666])
    right = fig.add_axes([.567, .222, .412, .666])
    for i, ax in enumerate((left, right)):
        low, high = (0, 1) if i == 0 else (1, 10)
        window = (r >= low) & (r <= high)
        ax.set_xlim(low, high)
        ax.set_ylim(-9.5, 40)
        ax.set_yticks([0, 10, 20, 30])
        ax.set_xticks([0, .25, .5, .75, 1] if i == 0 else [1, 2, 4, 6, 8, 10])
        if i == 0:
            ax.set_xticklabels(["0", "0.25", "0.50", "0.75", "1"])
        ax.tick_params(axis="y", pad=4, labelsize=10)
        ax.tick_params(axis="x", pad=3, labelsize=10)
        ax.grid(axis="y", lw=.45, color="#d7ddde")
        ax.axhline(0, lw=.80, color="#566064")
        ax.set_title(["A.  Relative to common weights", "B.  Relative to separate weights"][i],
                     fontsize=11, weight="bold", pad=5)
        ax.plot(r[window], gain[window], lw=2.05, color=navy, zorder=4)
    left.set_ylabel("Reduction in mean squared error (%)",
                    fontsize=10.55 if font == "Cormorant Garamond" else 8.2,
                    weight="bold", labelpad=4)
    fig.text(.53, .052, "Genuine differences relative to estimation noise  (B/N)",
             fontsize=11.5, weight="bold", ha="center")

    def mark(ax, x, dx, dy, ha, show=True):
        value = np.interp(x, r, gain)
        ax.scatter(x, value, s=24, color=navy, edgecolor="white", lw=.7,
                   zorder=5, clip_on=False)
        if show:
            ax.annotate(f"{value:.1f}%".replace("-", "\N{MINUS SIGN}"), (x, value),
                        xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                        fontsize=10.5, weight="bold", color=navy, zorder=7)
    mark(left, 0, 6, -4, "left")
    mark(left, .5, -6, 3, "right")
    mark(left, 1, -5, 4, "right")
    mark(right, 1, 6, 2, "left", show=False)
    mark(right, 2, 6, 5.5, "left")
    mark(right, 4, 5, 6, "left")
    mark(right, 10, -1, 7.5, "right")
    fig.savefig("risk.pdf", metadata=dict(Title="Gains from partial pooling relative to common and separate weights"))
    fig.savefig("risk.png", dpi=480)
    plt.close(fig)


if __name__ == "__main__":
    plot(*calculate())

