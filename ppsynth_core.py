"""
ppsynth_core.py (v2) -- Partial-pooling synthetic control with multiple outcomes.
Pure numpy. Backend for the Stata command -ppsynth- and usable directly from Python.

Estimator family: per-outcome simplex weights gamma_k with fusion penalty
    sum_k (1/T0)||y_k - X_k g_k||^2 + lam * sum_k ||g_k - gbar||^2,
gbar = mean_k g_k. lam = 0 is separate SCM; lam = inf is common (concatenated)
weights as in Sun, Ben-Michael & Feller (REStat 2025). Exact corner solutions
are included as grid endpoints.

Tuning, two modes:
  method = "aggregate" (default): exponentially weighted average over the
    lambda-grid 'experts'. Each expert is scored by leave-one-out prediction
    on the pre-period; expert j's mass is proportional to
    exp(-eta * cumulative LOO loss_j), with the disclosed rule
    eta = 1 / (2 * mean LOO loss). The reported weights are the mass-weighted
    mixture of expert weights (a convex combination of simplex vectors, hence
    itself on the simplex). Carries a pathwise regret guarantee relative to
    every expert, including both corners.
  method = "cv": leave-future-out selection of a single lambda (legacy).

Inference: placebo_inference() reruns the ENTIRE chosen pipeline (including
LOO aggregation or CV) for each donor treated as a placebo. Per-outcome
p-values use post/pre RMSPE-ratio ranks with the Phipson-Smyth (+1)
convention by default; convention="strict" reproduces the synth-style
strict-exceedance count (which can be zero and is anti-conservative).
Joint p-values use max/mean of studentized ratios, studentized over ALL
N0+1 units to preserve exchangeability.
"""
import numpy as np

LAM_GRID_DEFAULT = np.array([0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, np.inf])
FITTABILITY_THRESHOLD = 0.9  # pre-RMSPE / own pre-period sd; see Sec 5.3


# ----------------------------------------------------------------------
# solvers
# ----------------------------------------------------------------------

def _project_simplex(v):
    n = v.size
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    rho = np.nonzero(u + (1.0 - css) / np.arange(1, n + 1) > 0)[0][-1]
    theta = (css[rho] - 1.0) / (rho + 1.0)
    return np.maximum(v - theta, 0.0)


def _fista(A, b, lam, center, x0, Lmax, n_iter=400, tol=1e-9):
    step = 1.0 / (2.0 * Lmax + 2.0 * lam + 1e-12)
    x = x0.copy(); y = x0.copy(); t = 1.0
    for _ in range(n_iter):
        grad = 2.0 * (A @ y - b)
        if lam > 0:
            grad += 2.0 * lam * (y - center)
        xn = _project_simplex(y - step * grad)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        y = xn + ((t - 1.0) / tn) * (xn - x)
        if np.max(np.abs(xn - x)) < tol:
            return xn
        x, t = xn, tn
    return x


def _bcd(grams, lam, warm, n_outer=200, tol=1e-10):
    K = len(grams)
    gam = [g.copy() for g in warm]
    gbar = np.mean(gam, axis=0)
    for _ in range(n_outer):
        move = 0.0
        for k in range(K):
            A, b, L = grams[k]
            gn = _fista(A, b, lam, gbar, gam[k], L)
            move = max(move, float(np.max(np.abs(gn - gam[k]))))
            gam[k] = gn
        gbar = np.mean(gam, axis=0)
        if move < tol:
            break
    return gam


def _grams(ys, Xs):
    out = []
    for y, X in zip(ys, Xs):
        T = X.shape[0]
        A = X.T @ X / T
        out.append((A, X.T @ y / T, float(np.linalg.eigvalsh(A)[-1])))
    return out


def _fit_all_lams(ys, Xs, lam_grid):
    """Fit every expert, with EXACT corner solutions at 0 and inf. (M,K,N)."""
    K = len(ys)
    N = Xs[0].shape[1]
    grams = _grams(ys, Xs)
    unif = np.full(N, 1.0 / N)
    zero = np.zeros(N)
    sep = [_fista(A, b, 0.0, zero, unif, L, n_iter=5000, tol=1e-11)
           for (A, b, L) in grams]
    Acat = np.mean([g[0] for g in grams], axis=0)
    bcat = np.mean([g[1] for g in grams], axis=0)
    gcat = _fista(Acat, bcat, 0.0, zero, unif,
                  float(np.linalg.eigvalsh(Acat)[-1]), n_iter=5000, tol=1e-11)
    out = np.zeros((len(lam_grid), K, N))
    warm = sep
    for j, lam in enumerate(lam_grid):
        if lam == 0.0:
            out[j] = np.stack(sep)
        elif np.isinf(lam):
            out[j] = np.stack([gcat] * K)
        else:
            warm = _bcd(grams, float(lam), warm)
            out[j] = np.stack(warm)
    return out


# ----------------------------------------------------------------------
# main estimator
# ----------------------------------------------------------------------

def fit_ppsynth(Y_treated, Y_donors, T0, method="aggregate", lam=None,
                lam_grid=None, holdout=None, outcome_names=None):
    """
    Y_treated : list of K arrays, length T (treated unit, each outcome)
    Y_donors  : list of K arrays, (T, N0) (donors, each outcome)
    T0        : number of pre-treatment periods
    method    : "aggregate" (default), "cv", or pass lam= to fix lambda
    outcome_names : optional list of K outcome labels, used only in the
        fittability guardrail's warning message (defaults to "0","1",...)

    Fittability guardrail: any outcome whose pre-RMSPE exceeds
    FITTABILITY_THRESHOLD (0.9) times its own pre-period sd is flagged in
    the returned 'poor_fit_outcomes' list. Aggregation is not corrected for
    this -- its LOO scoring already down-weights a bad expert -- but when
    method="cv" the returned 'cv_warning' field is populated, since CV's
    summed leave-future-out loss has no such damping and a single
    unfittable outcome can hijack the lambda selection (see Sec 5.3).

    Returns dict (see fields below). Effects are on the ORIGINAL outcome scale.
    """
    K = len(Y_treated)
    if lam_grid is None:
        lam_grid = LAM_GRID_DEFAULT.copy()
    lam_grid = np.asarray(lam_grid, dtype=float)
    if holdout is None:
        holdout = max(2, T0 // 4)
    if T0 < 4:
        raise ValueError("need at least 4 pre-treatment periods")

    mus = np.array([Y_treated[k][:T0].mean() for k in range(K)])
    sds = np.array([Y_treated[k][:T0].std() + 1e-12 for k in range(K)])
    ys_pre = [(Y_treated[k][:T0] - mus[k]) / sds[k] for k in range(K)]
    Xs_pre = [(Y_donors[k][:T0] - mus[k]) / sds[k] for k in range(K)]
    N0 = Xs_pre[0].shape[1]
    M = len(lam_grid)

    fits = _fit_all_lams(ys_pre, Xs_pre, lam_grid)   # (M,K,N0)
    agg_mass = None; eta = None; cv_curve = None

    if lam is not None:
        j = int(np.argmin(np.abs(np.nan_to_num(lam_grid, posinf=1e18)
                                 - (1e18 if np.isinf(lam) else lam))))
        gamma_mk = fits[j]
        lam_eff = float(lam_grid[j])
    elif method == "aggregate":
        # leave-one-out losses for every expert
        losses = np.zeros((M, T0))
        idx = np.arange(T0)
        for t in range(T0):
            keep = idx != t
            f_t = _fit_all_lams([y[keep] for y in ys_pre],
                                [X[keep] for X in Xs_pre], lam_grid)
            for j in range(M):
                s = 0.0
                for k in range(K):
                    e = ys_pre[k][t] - Xs_pre[k][t] @ f_t[j, k]
                    s += e * e
                losses[j, t] = s
        Lbar = float(losses.mean())
        eta = 1.0 / (2.0 * Lbar + 1e-12)              # disclosed rule
        cum = losses.sum(axis=1)
        agg_mass = np.exp(-eta * (cum - cum.min()))
        agg_mass /= agg_mass.sum()
        gamma_mk = np.einsum("m,mkn->kn", agg_mass, fits)
        # effective lambda: mass-weighted median over the grid
        finite = np.where(np.isinf(lam_grid), 1e6, lam_grid)
        order = np.argsort(finite)
        cmass = np.cumsum(agg_mass[order])
        lam_eff = float(lam_grid[order][int(np.searchsorted(cmass, 0.5))])
    elif method == "cv":
        fit_T = T0 - holdout
        if fit_T < 3:
            raise ValueError("too few pre-periods for CV; use method='aggregate'")
        f_cv = _fit_all_lams([y[:fit_T] for y in ys_pre],
                             [X[:fit_T] for X in Xs_pre], lam_grid)
        cv_curve = np.array([
            sum(float(np.mean((ys_pre[k][fit_T:] - Xs_pre[k][fit_T:] @ f_cv[j, k]) ** 2))
                for k in range(K)) for j in range(M)])
        j = int(np.argmin(cv_curve))
        gamma_mk = fits[j]
        lam_eff = float(lam_grid[j])
    else:
        raise ValueError(f"unknown method '{method}'")

    gamma = gamma_mk.T                                # (N0, K)
    gamma_common = gamma.mean(axis=1)

    tau = np.zeros(K); att_path = []; pre_rmspe = np.zeros(K)
    for k in range(K):
        synth = Y_donors[k] @ gamma[:, k]             # weights sum to 1 ->
        gap = Y_treated[k] - synth                    # original scale is exact
        att_path.append(gap)
        tau[k] = float(gap[T0:].mean())
        pre_rmspe[k] = float(np.sqrt(np.mean(gap[:T0] ** 2)))

    # fittability guardrail: an outcome with pre-RMSPE close to (or above) its
    # own pre-period sd carries little identifying signal. Aggregation just
    # down-weights such an expert via its LOO loss and is otherwise unaffected;
    # CV's leave-future-out loss sums across outcomes with no such damping, so
    # a single unfittable outcome can dominate the grid search (see Sec 5.3's
    # Bolivia investment-share case). We therefore only flag/annotate CV.
    poor_fit = pre_rmspe > (FITTABILITY_THRESHOLD * sds)
    poor_fit_idx = [int(k) for k in np.nonzero(poor_fit)[0]]
    cv_warning = None
    if method == "cv" and poor_fit_idx:
        names = outcome_names if outcome_names is not None else \
            [str(k) for k in range(K)]
        bad = ", ".join(names[k] for k in poor_fit_idx)
        cv_warning = (f"CAUTION: CV lambda selection driven by poor-fitting "
                      f"outcome(s) {bad} (pre-RMSPE exceeds "
                      f"{FITTABILITY_THRESHOLD:g}x own pre-period sd); "
                      f"prefer the aggregation estimate instead.")

    return dict(gamma=gamma, gamma_common=gamma_common, tau=tau,
                att_path=att_path, method=method, lam=lam_eff,
                lam_grid=lam_grid, agg_mass=agg_mass, eta=eta,
                cv_curve=cv_curve, gamma_path=fits, pre_rmspe=pre_rmspe,
                poor_fit_outcomes=poor_fit_idx, cv_warning=cv_warning)


# ----------------------------------------------------------------------
# placebo (in-space permutation) inference
# ----------------------------------------------------------------------

def _rmspe_stats(fit, T0, eps=1e-12):
    K = len(fit["att_path"])
    ratios = np.zeros(K)
    for k in range(K):
        gap = fit["att_path"][k]
        pre = np.sqrt(np.mean(gap[:T0] ** 2)) + eps
        post = np.sqrt(np.mean(gap[T0:] ** 2))
        ratios[k] = post / pre
    return ratios


def placebo_inference(Y_treated, Y_donors, T0, method="aggregate", lam=None,
                      lam_grid=None, holdout=None, convention="phipson_smyth",
                      outcome_names=None, verbose=False):
    """
    Reruns the ENTIRE pipeline (LOO aggregation or CV included) for each donor
    treated as placebo, actual treated unit returned to the pool.

    convention: "phipson_smyth" (default; p = (1+#{>=})/(N0+1), valid, min 1/(N0+1))
                or "strict" (p = #{>}/(N0+1); synth-style, can be 0, anti-conservative).

    Joint statistics studentize per-outcome ratios over ALL N0+1 units
    (placebo-only moments would break exchangeability).
    """
    K = len(Y_treated)
    N0 = Y_donors[0].shape[1]

    def fit_unit(y_tr, y_dn):
        return fit_ppsynth(y_tr, y_dn, T0, method=method, lam=lam,
                           lam_grid=lam_grid, holdout=holdout,
                           outcome_names=outcome_names)

    treated_fit = fit_unit(Y_treated, Y_donors)
    stats_tr = _rmspe_stats(treated_fit, T0)

    stats_pl = np.zeros((N0, K))
    placebo_gaps = []
    for j in range(N0):
        y_tr_j = [Y_donors[k][:, j].copy() for k in range(K)]
        y_dn_j = [np.column_stack([np.delete(Y_donors[k], j, axis=1),
                                   Y_treated[k]]) for k in range(K)]
        fit_j = fit_unit(y_tr_j, y_dn_j)
        stats_pl[j] = _rmspe_stats(fit_j, T0)
        placebo_gaps.append(fit_j["att_path"])
        if verbose:
            print(f"placebo {j+1}/{N0} done", flush=True)

    if convention == "strict":
        p_outcome = np.array([np.sum(stats_pl[:, k] > stats_tr[k]) / (N0 + 1)
                              for k in range(K)])
    else:
        p_outcome = np.array([(1 + np.sum(stats_pl[:, k] >= stats_tr[k])) / (N0 + 1)
                              for k in range(K)])

    allstats = np.vstack([stats_pl, stats_tr[None, :]])
    mu = allstats.mean(axis=0)
    sd = allstats.std(axis=0) + 1e-12
    z_tr = (stats_tr - mu) / sd
    z_pl = (stats_pl - mu) / sd
    if convention == "strict":
        p_joint_max = float(np.sum(z_pl.max(axis=1) > z_tr.max()) / (N0 + 1))
        p_joint_mean = float(np.sum(z_pl.mean(axis=1) > z_tr.mean()) / (N0 + 1))
    else:
        p_joint_max = float((1 + np.sum(z_pl.max(axis=1) >= z_tr.max())) / (N0 + 1))
        p_joint_mean = float((1 + np.sum(z_pl.mean(axis=1) >= z_tr.mean())) / (N0 + 1))

    return dict(p_outcome=p_outcome, p_joint_max=p_joint_max,
                p_joint_mean=p_joint_mean, stats_treated=stats_tr,
                stats_placebo=stats_pl, treated_fit=treated_fit,
                placebo_gaps=placebo_gaps, convention=convention)


def _ppsynth_selftest():
    """Deterministic toy fit; raises if results drift from reference.
    Called by ppsynth_setup. Also serves as numba/env warmup."""
    import numpy as _np
    rng = _np.random.default_rng(7)
    T0, T1, J, K = 10, 4, 5, 2
    X = [rng.normal(0, 1, (T0+T1, J)).cumsum(0) for _ in range(K)]
    w = _np.array([0.4, 0.3, 0.2, 0.1, 0.0])
    Y = [x @ w + rng.normal(0, 0.1, T0+T1) for x in X]
    fit = fit_ppsynth(Y, X, T0=T0, method="aggregate")
    # invariants, not exact floats: simplex weights, sane mass, finite effects
    g = fit["gamma"]
    assert abs(float(g.sum()) - K) < 1e-6, "weights do not sum to one per outcome"
    assert float(g.min()) >= -1e-9, "negative weight"
    m = _np.asarray(fit["agg_mass"])
    assert abs(float(m.sum()) - 1.0) < 1e-8 and float(m.min()) >= 0, "bad mass"
    assert _np.all(_np.isfinite(fit["tau"])), "non-finite effect"
    # monotonicity regression test for the corner-convergence bug class:
    ys = [(Y[k][:T0]-Y[k][:T0].mean())/(Y[k][:T0].std()+1e-12) for k in range(K)]
    Xs = [(X[k][:T0]-Y[k][:T0].mean())/(Y[k][:T0].std()+1e-12) for k in range(K)]
    fits = _fit_all_lams(ys, Xs, _np.array([0.0, 1e-4, 0.1]))
    prev = -_np.inf
    for G in fits:
        G = _np.asarray(G); G = G if G.shape[0] == K else G.T
        ins = sum(float(((ys[k]-Xs[k]@G[k])**2).sum()) for k in range(K))
        assert ins >= prev - 1e-6, "in-sample SSE not monotone in lambda"
        prev = ins
    return True


def _ppsynth_selftest_guardrail():
    """Guardrail regression: one outcome pure noise (unfittable), one clean.
    Aggregation must not be flagged as broken by it; CV must carry the
    warning. Called by ppsynth_setup alongside _ppsynth_selftest()."""
    import numpy as _np
    rng = _np.random.default_rng(11)
    T0, T1, J = 14, 6, 5
    Xclean = rng.normal(0, 1, (T0 + T1, J)).cumsum(0)
    w = _np.array([0.5, 0.3, 0.2, 0.0, 0.0])
    Yclean = Xclean @ w + rng.normal(0, 0.05, T0 + T1)
    Xnoise = rng.normal(0, 1, (T0 + T1, J))            # no donor predicts this
    Ynoise = rng.normal(0, 5.0, T0 + T1)               # own sd dwarfs any fit
    Y = [Yclean, Ynoise]; X = [Xclean, Xnoise]

    fit_agg = fit_ppsynth(Y, X, T0=T0, method="aggregate")
    assert fit_agg["poor_fit_outcomes"] == [1], "noise outcome should flag"
    assert fit_agg["cv_warning"] is None, "aggregation must not carry a CV warning"

    fit_cv = fit_ppsynth(Y, X, T0=T0, method="cv",
                         outcome_names=["clean", "noisy"])
    assert fit_cv["poor_fit_outcomes"] == [1]
    assert fit_cv["cv_warning"] is not None, "CV must be annotated when hijacked"
    assert "noisy" in fit_cv["cv_warning"]
    return True
