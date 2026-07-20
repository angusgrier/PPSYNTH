"""Numba-JIT core: simplex projection, FISTA QP, BCD partial pooling."""
import numpy as np
from numba import njit

@njit(cache=True)
def project_simplex_nb(v):
    n = v.shape[0]
    u = np.sort(v)[::-1]
    css = 0.0
    rho = -1
    theta = 0.0
    for j in range(n):
        css += u[j]
        t = (css - 1.0) / (j + 1)
        if u[j] - t > 0:
            rho = j
            theta = t
    out = np.empty(n)
    for i in range(n):
        d = v[i] - theta
        out[i] = d if d > 0 else 0.0
    return out

@njit(cache=True)
def fista_qp(A, b, lam, center, x0, Lmax, n_iter, tol):
    step = 1.0 / (2.0 * Lmax + 2.0 * lam + 1e-12)
    x = x0.copy()
    y = x0.copy()
    t = 1.0
    for it in range(n_iter):
        g = 2.0 * (A @ y - b)
        if lam > 0:
            g = g + 2.0 * lam * (y - center)
        xn = project_simplex_nb(y - step * g)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        y = xn + ((t - 1.0) / tn) * (xn - x)
        mv = 0.0
        for i in range(x.shape[0]):
            d = abs(xn[i] - x[i])
            if d > mv:
                mv = d
        x = xn
        t = tn
        if mv < tol:
            break
    return x

@njit(cache=True)
def bcd_partial(XtX, Xty, L, lam, warm, n_outer, n_inner, tol):
    K, N = warm.shape
    gam = warm.copy()
    gbar = np.zeros(N)
    for k in range(K):
        gbar += gam[k]
    gbar /= K
    for _ in range(n_outer):
        move = 0.0
        for k in range(K):
            gn = fista_qp(XtX[k], Xty[k], lam, gbar, gam[k], L[k], n_inner, 1e-9)
            for i in range(N):
                d = abs(gn[i] - gam[k, i])
                if d > move:
                    move = d
            gam[k] = gn
        gbar[:] = 0.0
        for k in range(K):
            gbar += gam[k]
        gbar /= K
        if move < tol:
            break
    return gam
