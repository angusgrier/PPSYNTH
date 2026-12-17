"""Table D.1: dispersion of population weights, given loadings and factor histories."""

import argparse

import numpy as np


def optimum(A, b):
    """Minimize w'Aw - 2b'w on the simplex. Check the KKT conditions."""
    active = np.ones(len(b), dtype=bool)
    for _ in range(100):
        # The equality-constrained solution on this face is x + mu*z.
        rhs = np.column_stack((b[active], np.ones(active.sum())))
        x, z = np.linalg.solve(A[np.ix_(active, active)], rhs).T
        mu = (1 - x.sum()) / z.sum()
        w = np.zeros_like(b)
        w[active] = x + mu * z
        if w.min() < -1e-12:
            active[w < 0] = False
            continue
        # A donor eliminated in an earlier step may need to reenter.
        residual = A @ w - b - mu
        if abs(w.sum() - 1) > 1e-10 or np.max(np.abs(residual[active])) > 1e-10:
            raise ArithmeticError("Equality or stationarity check failed")
        if residual.min() >= -1e-10:
            return w
        active[residual.argmin()] = True
    raise ArithmeticError("No optimal solution found")


def dispersion(c, t0, rep):
    # Match the baseline simulation seed and draw order, including the eight
    # posttreatment innovations per outcome. Only pretreatment dates enter risk.
    rng = np.random.default_rng(int(1_000_000 + 10_000 * c * 100) + rep)
    donors = rng.uniform(size=(20, 2))
    treated = rng.dirichlet(np.full(20, 0.6)) @ donors
    deviations = rng.normal(size=(21, 4, 2)) * 0.35
    loadings = np.vstack((treated, donors))[:, None, :] + c * deviations
    factors = rng.normal(size=(4, t0 + 8, 2))[:, :t0, :]
    for t in range(1, t0):
        factors[:, t] += 0.7 * factors[:, t - 1]

    # Average over transitory noise analytically. The treated noise variance
    # is constant in w, but donor noise contributes sigma^2 times w'w.
    signals = np.einsum("ikr,ktr->kit", loadings, factors)
    X, y = signals[:, 1:], signals[:, 0]
    A = X @ X.transpose(0, 2, 1) / t0 + 0.5**2 * np.eye(20)
    b = np.einsum("kjt,kt->kj", X, y) / t0
    W = np.stack([optimum(A[k], b[k]) for k in range(4)])
    return np.sum((W - W.mean(axis=0)) ** 2)


def table(t0):
    levels = np.array([0, 0.15, 0.30, 0.50, 0.75, 1.0, 1.5, 2.5])
    corr = 1 / (1 + 1.47 * levels**2)
    draws = np.array([[dispersion(c, t0, r) for r in range(1000)] for c in levels])
    means, medians = draws.mean(axis=1), np.median(draws, axis=1)
    print(f"T0 = {t0}, 1,000 replications per row")
    print("correlation     mean     median")
    for rho, mean, median in zip(corr, means, medians):
        print(f"{rho:11.3f}  {mean:.5f}    {median:.5f}")
    # No ties in the design correlations or sample means.
    ranks = np.argsort(np.argsort(np.stack((corr, means)), axis=1), axis=1)
    print(f"Spearman: {np.corrcoef(ranks)[0, 1]:.3f}")
    print(f"Pearson:  {np.corrcoef(corr, means)[0, 1]:.3f}")
    if not (np.all(np.diff(means) > 0) and np.all(np.diff(medians) > 0)):
        raise ArithmeticError("The two series are not both strictly increasing")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="also check T0 = 5, 8, 30")
    args = parser.parse_args()
    for periods in ([15, 5, 8, 30] if args.all else [15]):
        table(periods)
