"""Section 4 Monte Carlo experiment: Appendix D.1 and the grid check in E.1."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import fast_core as fc

DEFAULT = np.array([0, .01, .03, .1, .3, 1, 3, 10, 30, np.inf])
REFINED = np.sort(np.r_[DEFAULT, np.sqrt(DEFAULT[1:-2] * DEFAULT[2:-1])])


def make_panel(rng, N=20, T0=15, T1=8, K=4, r=2, c=0.0, sigma=0.5,
                  rho_cross=None, phi=0.7):
    resemb_donor = rng.uniform(0.0, 1.0, size=(N, r))         # resemblance profiles
    w_true = rng.dirichlet(np.ones(N) * 0.6)
    resemb = np.vstack([w_true @ resemb_donor, resemb_donor])  # (N+1, r)
    dev = rng.normal(0.0, 1.0, size=(N + 1, K, r)) * 0.35      # per-outcome deviations
    resemb_k = resemb[:, None, :] + c * dev                    # (N+1, K, r)

    T = T0 + T1
    def ar(shocks):
        f = np.zeros_like(shocks)
        for t in range(shocks.shape[0]):
            f[t] = phi * (f[t-1] if t > 0 else 0) + shocks[t]
        return f
    # Baseline draws skip the unused common factor; maintain the original seed stream.
    if rho_cross is not None:
        common = ar(rng.normal(0, 1.0, size=(T, r)))
    F = np.empty((K, T, r))
    for k in range(K):
        own = ar(rng.normal(0, 1.0, size=(T, r)))
        F[k] = own if rho_cross is None else np.sqrt(rho_cross) * common + np.sqrt(1.0 - rho_cross) * own

    eps = rng.normal(0, sigma, size=(N + 1, K, T))
    Y = np.einsum("ikr,ktr->ikt", resemb_k, F) + eps
    y_pre  = [Y[0, k, :T0] for k in range(K)]
    y_post = [Y[0, k, T0:] for k in range(K)]
    X_pre  = [Y[1:, k, :T0].T for k in range(K)]
    X_post = [Y[1:, k, T0:].T for k in range(K)]
    return y_pre, y_post, X_pre, X_post

def _grams(ys, Xs, K):
    A = np.stack([X.T @ X / X.shape[0] for X in Xs])
    b = np.stack([Xs[k].T @ ys[k] / Xs[k].shape[0] for k in range(K)])
    L = np.array([np.linalg.eigvalsh(A[k])[-1] for k in range(K)])
    return A, b, L

def _fit_all(ys, Xs, K, Nn, grid, warm_fits=None, n_outer=40, n_inner=60):
    A, b, L = _grams(ys, Xs, K)
    zero = np.zeros(Nn); unif = np.full(Nn, 1.0/Nn)
    if warm_fits is None:
        sep = np.stack([fc.fista_qp(A[k], b[k], 0.0, zero, unif, L[k], 400, 1e-9) for k in range(K)])
    else:
        sep = np.stack([fc.fista_qp(A[k], b[k], 0.0, zero, warm_fits[0, k], L[k], 200, 1e-9) for k in range(K)])
    Ac = A.mean(0); bc = b.mean(0)
    w0 = unif if warm_fits is None else warm_fits[-1, 0]
    gcat = fc.fista_qp(Ac, bc, 0.0, zero, w0, np.linalg.eigvalsh(Ac)[-1], 300, 1e-9)
    out = np.zeros((len(grid), K, Nn))
    warm = sep.copy()
    for j, lam in enumerate(grid):
        if lam == 0.0: out[j] = sep
        elif np.isinf(lam): out[j] = np.stack([gcat]*K)
        else:
            init = warm if warm_fits is None else warm_fits[j]
            warm = fc.bcd_partial(A, b, L, lam, init.copy(), n_outer, n_inner, 1e-8)
            out[j] = warm
    return out

def one_rep(seed, c, grid, N=20, T0=15, T1=8, K=4, sigma=0.5, rho=None, holdout=None):
    if holdout is None: holdout = max(2, T0 // 4)
    rng = np.random.default_rng(seed)
    y_pre, y_post, X_pre, X_post = make_panel(rng, N, T0, T1, K, 2, c, sigma, rho)
    mus = np.array([y.mean() for y in y_pre]); sds = np.array([y.std()+1e-12 for y in y_pre])
    ys = [(y_pre[k]-mus[k])/sds[k] for k in range(K)]
    Xs = [(X_pre[k]-mus[k])/sds[k] for k in range(K)]
    yp = [(y_post[k]-mus[k])/sds[k] for k in range(K)]
    Xp = [(X_post[k]-mus[k])/sds[k] for k in range(K)]
    Nn = Xs[0].shape[1]
    eff = lambda gam: np.array([np.mean(yp[k] - Xp[k] @ gam[k]) for k in range(K)])

    fits = _fit_all(ys, Xs, K, Nn, grid)
    res = {}
    res["separate"] = eff(fits[0]); res["concat"] = eff(fits[-1])
    # SBMF averaging: SCM on the standardized average index
    ybar = np.mean(ys, 0); Xbar = np.mean(Xs, 0); T = Xbar.shape[0]
    Aa = Xbar.T@Xbar/T; ba = Xbar.T@ybar/T
    gav = fc.fista_qp(Aa, ba, 0.0, np.zeros(Nn), np.full(Nn,1.0/Nn),
                      np.linalg.eigvalsh(Aa)[-1], 400, 1e-9)
    res["average"] = eff(np.stack([gav]*K))
    res["grid"] = np.stack([eff(fit) for fit in fits])

    # LOO losses, warm-started from full-sample fits
    T0_ = ys[0].shape[0]
    losses = np.zeros((len(grid), T0_))
    idx = np.arange(T0_)
    for t in range(T0_):
        keep = idx != t
        f_t = _fit_all([y[keep] for y in ys], [X[keep] for X in Xs], K, Nn, grid,
                       warm_fits=fits, n_outer=15, n_inner=40)
        for j in range(len(grid)):
            s = 0.0
            for k in range(K):
                e = ys[k][t] - Xs[k][t] @ f_t[j, k]
                s += e * e
            losses[j, t] = s
    Lbar = losses.mean(); eta = 1.0/(2.0*Lbar + 1e-12)
    cum = losses.sum(1)
    w = np.exp(-eta*(cum - cum.min())); w /= w.sum()
    res["pp_agg"] = eff(np.einsum("m,mkn->kn", w, fits))
    res["agg_mass"] = w

    fit_s = slice(0, T0-holdout); val_s = slice(T0-holdout, T0)
    f_cv = _fit_all([y[fit_s] for y in ys], [X[fit_s] for X in Xs], K, Nn, grid,
                    warm_fits=fits, n_outer=20, n_inner=40)
    errs = np.array([sum(np.mean((ys[k][val_s]-Xs[k][val_s]@f_cv[j,k])**2)
                         for k in range(K)) for j in range(len(grid))])
    res["pp_cv"] = res["grid"][int(np.argmin(errs))]
    return res



def designs():
    """Yield each cell's label, parameters, and original first random seed."""
    short = [0, .5, 1, 2.5]
    full = [0, .15, .3, .5, .75, 1, 1.5, 2.5]
    for t in [15, 8, 5, 30]:
        for c in short if t == 5 else full:
            seed = int(1e6 + 1e4*c*100)
            yield f"pq_T{t}_c{c:.2f}", t, 4, None, .5, c, seed, seed
    for k, rho, sigma in [(4, .5, .5), (4, 1, .5), (4, 0, 1.5), (4, 1, 1.5), (8, 1, .5)]:
        for c in short:
            base = 1e4*c*100 + 3e5*rho
            if k == 8:
                seed, prefix = 4e6 + base + 11*k, "K8_"
            elif sigma > .5:
                seed, prefix = 3105000 + base, "sig1.5_"
                if c == rho == 0:
                    seed = 4050000
            else:
                seed, prefix = 2e6 + base, ""
            # The archived high-noise runs used different seeds in six cells.
            seed17 = 3600000 + 1e4*c + 3e5*rho if sigma > .5 else seed
            yield (f"pq_{prefix}rho{rho:.1f}_T15_c{c:.2f}",
                   15, k, rho, sigma, c, int(seed), int(seed17))


def summarize(design, source, refined):
    label, t, k, rho, sigma, c, seed, seed17 = design
    result = dict(cell=label, T0=t, K=k, rho=rho or 0, sigma=sigma, c=c,
                  correlation=1/(1+1.47*c*c), seed=seed, seed17=seed17, n=len(source))
    # The oracle uses one fixed penalty per design, not one per realization.
    grid = np.stack([r["grid"] for r in source])
    j = np.argmin(np.mean(grid**2, axis=(0, 2)))
    result["oracle_lambda"] = DEFAULT[j]
    for field, series in [("separate", grid[:, 0]), ("common", grid[:, -1]),
                          ("oracle", grid[:, j]), ("cv", [r["pp_cv"] for r in source]),
                          ("averaged", [r["pp_agg"] for r in source])]:
        sq = np.square(series)
        result[field] = np.sqrt(sq.mean())
        result[field + "_se"] = sq.std(ddof=1) / np.sqrt(sq.size) / (2*result[field])
    result["index"] = np.sqrt(np.mean(np.square([row["average"] for row in source])))
    for field in ["pp_agg", "pp_cv", "separate", "concat"]:
        result[{"pp_agg": "averaged17", "pp_cv": "cv17",
                "separate": "separate17", "concat": "common17"}[field]] = np.sqrt(
            np.mean(np.square([row[field] for row in refined])))
    for penalty, weight in zip(DEFAULT, np.mean([r["agg_mass"] for r in source], axis=0)):
        result[f"weight_{penalty:g}"] = weight
    return result


def run_one(task):
    design, reps = task
    label, t, k, rho, sigma, c, seed, seed17 = design
    def run(grid, start):
        return [one_rep(start+i, c, grid, T0=t, K=k, rho=rho, sigma=sigma)
                for i in range(reps)]
    return summarize(design, run(DEFAULT, seed), run(REFINED, seed17))


def write_results(path, results):
    with path.open('w', newline='') as stream:
        for i, row in enumerate(results):
            if i == 0:
                writer = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
            print(f"{i+1}: {row['cell']} ({row['n']} draws)", flush=True)


if __name__ == "__main__":
    import multiprocessing
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--reps", type=int, default=1000)
    parser.add_argument("--cell", choices=[d[0] for d in designs()])
    parser.add_argument("--paired", action="store_true", help="Use identical seeds for both grids in every design.")
    parser.add_argument("--out", type=Path, default=HERE / "rerun.csv")
    opts = parser.parse_args()
    if opts.reps < 1 or opts.workers < 1:
        parser.error("Choose a positive number of replications and workers.")
    if opts.out.resolve() == HERE / "designs.csv":
        parser.error("Keep designs.csv as the reference. Choose another file.")
    tasks = [(d, opts.reps) for d in designs() if not opts.cell or opts.cell == d[0]]
    if opts.paired:
        tasks = [(d[:-1] + (d[-2],), n) for d, n in tasks]
    with multiprocessing.get_context("spawn").Pool(opts.workers) as pool:
        write_results(opts.out, pool.imap(run_one, tasks))
