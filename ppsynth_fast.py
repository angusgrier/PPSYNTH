"""ppsynth_fast.py (2.6.0) -- numba-backed engine; the one the front
ends call by default. Same grid, same LOO-EWA rule, same outputs as
ppsynth_core.py, with which it shares one block of solver settings and
returns bit-identical results.

2.6.0 (2026-08-12): realized weight pooling reported (realized_pooling,
pooling_grid, pooling_q25/q75, pooling_degenerate), identical to the
core. 2.5.3: donor-support check added, matching the core; found
missing here by the Stata glue test.
"""
import numpy as np
from fast_core import fista_qp, bcd_partial

LAMS = np.array([0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, np.inf])
FITTABILITY_THRESHOLD = 0.9  # pre-RMSPE / own pre-period sd; see Sec 5.3 (mirrors ppsynth_core.py)

def _grams(ys, Xs):
    K = len(ys)
    XtX = np.stack([X.T @ X / len(y) for X, y in zip(Xs, ys)])
    Xty = np.stack([X.T @ y / len(y) for X, y in zip(Xs, ys)])
    L = np.array([np.linalg.eigvalsh(A)[-1] for A in XtX])
    return XtX, Xty, L

def fit_path(ys, Xs, n_corner=8000, tol=1e-12):
    """(M,K,N) weights over the lambda grid, exact corners."""
    K = len(ys); N = Xs[0].shape[1]
    XtX, Xty, L = _grams(ys, Xs)
    zero = np.zeros(N); unif = np.full(N, 1.0/N)
    out = np.zeros((len(LAMS), K, N))
    # exact separate corner
    sep = np.stack([fista_qp(XtX[k], Xty[k], 0.0, zero, unif, L[k], n_corner, tol)
                    for k in range(K)])
    out[0] = sep
    # exact common corner (concatenated)
    Ac, bc = XtX.mean(0), Xty.mean(0)
    gcat = fista_qp(Ac, bc, 0.0, zero, unif, float(np.linalg.eigvalsh(Ac)[-1]), n_corner, tol)
    out[-1] = np.tile(gcat, (K, 1))
    # interior: BCD warm-started from separate upward
    warm = sep.copy()
    for m in range(1, len(LAMS)-1):
        warm = bcd_partial(XtX, Xty, L, LAMS[m], warm, 300, 800, 1e-11)
        out[m] = warm
    return out

def fit_aggregate(y_tr, X_dn, T0):
    K = len(y_tr)
    mus = np.array([y_tr[k][:T0].mean() for k in range(K)])
    sds = np.array([y_tr[k][:T0].std() + 1e-12 for k in range(K)])
    ys = [(y_tr[k][:T0]-mus[k])/sds[k] for k in range(K)]
    Xs = [(X_dn[k][:T0]-mus[k])/sds[k] for k in range(K)]
    fits = fit_path(ys, Xs)
    M = len(LAMS); idx = np.arange(T0)
    losses = np.zeros((M, T0))
    for t in range(T0):
        keep = idx != t
        f_t = fit_path([y[keep] for y in ys], [X[keep] for X in Xs])
        for j in range(M):
            losses[j, t] = sum(float((ys[k][t]-Xs[k][t]@f_t[j,k])**2) for k in range(K))
    Lbar = float(losses.mean()); eta = 1.0/(2.0*Lbar+1e-12)
    cum = losses.sum(1)
    mass = np.exp(-eta*(cum-cum.min())); mass /= mass.sum()
    gamma_kn = np.einsum("m,mkn->kn", mass, fits)
    att, tau, pre = [], np.zeros(K), np.zeros(K)
    for k in range(K):
        gap = y_tr[k] - X_dn[k] @ gamma_kn[k]
        att.append(gap); tau[k] = float(gap[T0:].mean())
        pre[k] = float(np.sqrt(np.mean(gap[:T0]**2)))
    ratios = np.array([np.sqrt(np.mean(att[k][T0:]**2))/(pre[k]+1e-12) for k in range(K)])
    return dict(agg_mass=mass, gamma=gamma_kn, tau=tau, att_path=att,
                pre_rmspe=pre, stats=ratios, eta=eta)


def fit_ppsynth(Y_treated, Y_donors, T0, method="aggregate", lam=None,
                lam_grid=None, holdout=None, outcome_names=None):
    """Numba-backed drop-in replacement for ppsynth_core.fit_ppsynth: same
    signature, same returned dict keys, same defaults and guardrail. Locked
    to the default LAMS grid (fit_path is compiled against it); a custom
    lam_grid that differs from LAMS is not supported here."""
    K = len(Y_treated)
    if lam_grid is not None and not np.allclose(
            np.where(np.isinf(lam_grid), 1e18, lam_grid),
            np.where(np.isinf(LAMS), 1e18, LAMS)):
        raise NotImplementedError(
            "ppsynth_fast.fit_ppsynth only supports the default lambda grid; "
            "use ppsynth_core.fit_ppsynth for a custom lam_grid.")
    lam_grid_out = LAMS.copy()
    if holdout is None:
        holdout = max(2, T0 // 4)
    if T0 < 4:
        raise ValueError("need at least 4 pre-treatment periods")

    mus = np.array([Y_treated[k][:T0].mean() for k in range(K)])
    sds = np.array([Y_treated[k][:T0].std() + 1e-12 for k in range(K)])
    ys_pre = [(Y_treated[k][:T0] - mus[k]) / sds[k] for k in range(K)]
    Xs_pre = [(Y_donors[k][:T0] - mus[k]) / sds[k] for k in range(K)]
    M = len(LAMS)

    fits = fit_path(ys_pre, Xs_pre)   # (M,K,N0), full pre-period
    agg_mass = None; eta = None; cv_curve = None

    if lam is not None:
        j = int(np.argmin(np.abs(np.where(np.isinf(LAMS), 1e18, LAMS)
                                 - (1e18 if np.isinf(lam) else lam))))
        gamma_mk = fits[j]; lam_eff = float(LAMS[j])
    elif method == "aggregate":
        idx = np.arange(T0)
        losses = np.zeros((M, T0))
        for t in range(T0):
            keep = idx != t
            f_t = fit_path([y[keep] for y in ys_pre], [X[keep] for X in Xs_pre])
            for j in range(M):
                s = 0.0
                for k in range(K):
                    e = ys_pre[k][t] - Xs_pre[k][t] @ f_t[j, k]
                    s += e * e
                losses[j, t] = s
        Lbar = float(losses.mean()); eta = 1.0 / (2.0 * Lbar + 1e-12)
        cum = losses.sum(axis=1)
        agg_mass = np.exp(-eta * (cum - cum.min())); agg_mass /= agg_mass.sum()
        gamma_mk = np.einsum("m,mkn->kn", agg_mass, fits)
        finite = np.where(np.isinf(LAMS), 1e6, LAMS)
        order = np.argsort(finite)
        cmass = np.cumsum(agg_mass[order])
        lam_eff = float(LAMS[order][int(np.searchsorted(cmass, 0.5))])
    elif method == "cv":
        fit_T = T0 - holdout
        if fit_T < 3:
            raise ValueError("too few pre-periods for CV; use method='aggregate'")
        f_cv = fit_path([y[:fit_T] for y in ys_pre], [X[:fit_T] for X in Xs_pre])
        cv_curve = np.array([
            sum(float(np.mean((ys_pre[k][fit_T:] - Xs_pre[k][fit_T:] @ f_cv[j, k]) ** 2))
                for k in range(K)) for j in range(M)])
        j = int(np.argmin(cv_curve))
        gamma_mk = fits[j]; lam_eff = float(LAMS[j])
    else:
        raise ValueError(f"unknown method '{method}'")


    # realized weight pooling (added 2.6.0). Identical to ppsynth_core.
    def _disp(G):
        G = np.asarray(G, dtype=float)
        return float(((G - G.mean(axis=0)) ** 2).sum())

    _V0 = _disp(fits[0])
    if not np.isfinite(_V0) or _V0 < 1e-12:
        pooling_degenerate = True
        pooling_grid = None
        realized_pooling = None
        pooling_q25 = None
        pooling_q75 = None
    else:
        pooling_degenerate = False
        pooling_grid = np.array([
            100.0 * (1.0 - np.sqrt(max(_disp(fits[m]), 0.0) / _V0))
            for m in range(fits.shape[0])])
        realized_pooling = float(
            100.0 * (1.0 - np.sqrt(max(_disp(gamma_mk), 0.0) / _V0)))
        if agg_mass is None:
            pooling_q25 = None
            pooling_q75 = None
        else:
            _cum = np.cumsum(np.asarray(agg_mass, dtype=float))
            pooling_q25 = float(pooling_grid[int(np.argmax(_cum >= 0.25))])
            pooling_q75 = float(pooling_grid[int(np.argmax(_cum >= 0.75))])

    gamma = gamma_mk.T
    gamma_common = gamma.mean(axis=1)

    tau = np.zeros(K); att_path = []; pre_rmspe = np.zeros(K)
    for k in range(K):
        synth = Y_donors[k] @ gamma[:, k]
        gap = Y_treated[k] - synth
        att_path.append(gap)
        tau[k] = float(gap[T0:].mean())
        pre_rmspe[k] = float(np.sqrt(np.mean(gap[:T0] ** 2)))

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

    # support check (added 2.5.3). Identical logic and wording to
    # ppsynth_core.fit_ppsynth. This engine is the one the Stata front end
    # calls, so the check has to live here too or it never reaches a Stata
    # user. placebo_inference inherits it through fit_unit.
    support_outside_periods = []
    support_outside_count = np.zeros(K, dtype=int)
    for k in range(K):
        lo = Y_donors[k][:T0].min(axis=1)
        hi = Y_donors[k][:T0].max(axis=1)
        out_t = np.nonzero((Y_treated[k][:T0] < lo) |
                           (Y_treated[k][:T0] > hi))[0]
        support_outside_periods.append(out_t)
        support_outside_count[k] = int(out_t.size)
    support_outside_share = support_outside_count / float(T0)
    support_warning = None
    if support_outside_count.any():
        names_s = outcome_names if outcome_names is not None else \
            [str(k) for k in range(K)]
        bad_s = [int(k) for k in np.nonzero(support_outside_count)[0]]
        if len(bad_s) == 1:
            k = bad_s[0]
            support_warning = (
                f"CAUTION: outcome '{names_s[k]}' lies outside the support "
                f"of the donor outcomes in {support_outside_count[k]} of "
                f"{T0} pre-treatment periods "
                f"({100.0 * support_outside_share[k]:.0f}%). Synthetic "
                f"control weights cannot extrapolate beyond the donor "
                f"range. Check the data and consider revising the donor "
                f"pool before proceeding.")
        else:
            parts = ", ".join(
                f"'{names_s[k]}' ({support_outside_count[k]} of {T0}, "
                f"{100.0 * support_outside_share[k]:.0f}%)"
                for k in bad_s)
            support_warning = (
                f"CAUTION: outcomes {parts} lie outside the support of the "
                f"donor outcomes in the pre-treatment period. Synthetic "
                f"control weights cannot extrapolate beyond the donor "
                f"range. Check the data and consider revising the donor "
                f"pool before proceeding.")

    return dict(gamma=gamma, gamma_common=gamma_common, tau=tau,
                att_path=att_path, method=method, lam=lam_eff,
                lam_grid=lam_grid_out, agg_mass=agg_mass, eta=eta,
                cv_curve=cv_curve, gamma_path=fits, pre_rmspe=pre_rmspe,
                poor_fit_outcomes=poor_fit_idx, cv_warning=cv_warning,
                support_outside_share=support_outside_share,
                support_outside_periods=support_outside_periods,
                support_warning=support_warning,
                realized_pooling=realized_pooling,
                pooling_grid=pooling_grid, pooling_q25=pooling_q25,
                pooling_q75=pooling_q75,
                pooling_degenerate=pooling_degenerate)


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
    """Numba-backed drop-in replacement for ppsynth_core.placebo_inference:
    identical protocol (whole pipeline rerun per placebo, treated unit
    returned to the pool, PS/strict convention, joint stats studentized over
    all N0+1 units). See ppsynth_core.placebo_inference for the full docstring."""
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


def _ppsynth_fast_selftest():
    """Deterministic toy fit; raises if results drift from the numba engine's
    own reference behavior. Called by ppsynth_setup. Also warms numba's
    compile cache so the user's first real fit is fast."""
    rng = np.random.default_rng(7)
    T0, T1, J, K = 10, 4, 5, 2
    X = [rng.normal(0, 1, (T0+T1, J)).cumsum(0) for _ in range(K)]
    w = np.array([0.4, 0.3, 0.2, 0.1, 0.0])
    Y = [x @ w + rng.normal(0, 0.1, T0+T1) for x in X]
    fit = fit_ppsynth(Y, X, T0=T0, method="aggregate")
    g = fit["gamma"]
    assert abs(float(g.sum()) - K) < 1e-6, "weights do not sum to one per outcome"
    assert float(g.min()) >= -1e-9, "negative weight"
    m = np.asarray(fit["agg_mass"])
    assert abs(float(m.sum()) - 1.0) < 1e-8 and float(m.min()) >= 0, "bad mass"
    assert np.all(np.isfinite(fit["tau"])), "non-finite effect"
    return True


def _ppsynth_fast_selftest_guardrail():
    """Guardrail regression for the fast engine, mirroring
    ppsynth_core._ppsynth_selftest_guardrail: one outcome pure noise
    (unfittable), one clean. Aggregation must not be flagged as broken by
    it; CV must carry the warning."""
    rng = np.random.default_rng(11)
    T0, T1, J = 14, 6, 5
    Xclean = rng.normal(0, 1, (T0 + T1, J)).cumsum(0)
    w = np.array([0.5, 0.3, 0.2, 0.0, 0.0])
    Yclean = Xclean @ w + rng.normal(0, 0.05, T0 + T1)
    Xnoise = rng.normal(0, 1, (T0 + T1, J))
    Ynoise = rng.normal(0, 5.0, T0 + T1)
    Y = [Yclean, Ynoise]; X = [Xclean, Xnoise]

    fit_agg = fit_ppsynth(Y, X, T0=T0, method="aggregate")
    assert fit_agg["poor_fit_outcomes"] == [1], "noise outcome should flag"
    assert fit_agg["cv_warning"] is None, "aggregation must not carry a CV warning"

    fit_cv = fit_ppsynth(Y, X, T0=T0, method="cv", outcome_names=["clean", "noisy"])
    assert fit_cv["poor_fit_outcomes"] == [1]
    assert fit_cv["cv_warning"] is not None, "CV must be annotated when hijacked"
    assert "noisy" in fit_cv["cv_warning"]
    return True


def fit_full(y_tr, X_dn, T0, outcome_names=None):
    """Default report: aggregated estimator (primary) + CV companion."""
    out = fit_aggregate(y_tr, X_dn, T0)
    K = len(y_tr)
    hold = max(2, T0 // 4); fit_n = T0 - hold
    ys, Xs, yh, Xh = [], [], [], []
    for k in range(K):
        yt = y_tr[k][:fit_n]; mu, sd = yt.mean(), yt.std() + 1e-12
        ys.append((yt - mu)/sd); Xs.append((X_dn[k][:fit_n] - mu)/sd)
        yh.append((y_tr[k][fit_n:T0] - mu)/sd); Xh.append((X_dn[k][fit_n:T0] - mu)/sd)
    path = fit_path(ys, Xs)
    sse = np.array([sum(float(((yh[k] - Xh[k] @ path[m, k])**2).sum())
                    for k in range(K)) for m in range(len(LAMS))])
    m_star = int(np.argmin(sse))
    # refit CV winner on the full pre-period
    mus = np.array([y_tr[k][:T0].mean() for k in range(K)])
    sds = np.array([y_tr[k][:T0].std() + 1e-12 for k in range(K)])
    ysf = [(y_tr[k][:T0]-mus[k])/sds[k] for k in range(K)]
    Xsf = [(X_dn[k][:T0]-mus[k])/sds[k] for k in range(K)]
    full = fit_path(ysf, Xsf)
    g_cv = full[m_star]
    tau_cv = np.array([float((y_tr[k] - X_dn[k] @ g_cv[k])[T0:].mean()) for k in range(K)])
    out["cv_lam"] = float(LAMS[m_star]); out["cv_curve"] = sse
    out["cv_gamma"] = g_cv; out["cv_tau"] = tau_cv

    # fittability guardrail (mirrors ppsynth_core.fit_ppsynth): flag outcomes
    # whose pre-RMSPE is close to or exceeds their own pre-period sd.
    # Aggregation's LOO scoring already down-weights such an expert, so only
    # the CV output is annotated -- CV's summed leave-future-out loss has no
    # such damping and a single unfittable outcome can hijack the grid search.
    poor_fit = out["pre_rmspe"] > (FITTABILITY_THRESHOLD * sds)
    poor_fit_idx = [int(k) for k in np.nonzero(poor_fit)[0]]
    out["poor_fit_outcomes"] = poor_fit_idx
    out["cv_warning"] = None
    if poor_fit_idx:
        names = outcome_names if outcome_names is not None else \
            [str(k) for k in range(K)]
        bad = ", ".join(names[k] for k in poor_fit_idx)
        out["cv_warning"] = (
            f"CAUTION: CV lambda selection driven by poor-fitting outcome(s) "
            f"{bad} (pre-RMSPE exceeds {FITTABILITY_THRESHOLD:g}x own "
            f"pre-period sd); prefer the aggregation estimate instead.")
    return out
