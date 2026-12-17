"""Meet Me in the Middle: direct comparisons with common and separate weights.
Corollary 2 and Online Appendix C.5.

Run: python3 verify_endpoint_risk.py            (Python 3.10+, standard library)
     python3 verify_endpoint_risk.py --numbers  (also needs NumPy and SciPy)

This certificate concerns the limiting experiment in Corollary 1 only:
J=20, K=4, g=1, the ten stated penalties and the original error assumptions.
Risk is D, excluding the common term and measured in units of N, not RMSE.
It neither changes the estimator nor proves a finite sample comparison.

Conclusions for every fixed r >= 0:
    D_LOO - r < 0.016; D_LOO - 1 < 0.007.
    D_LOO < min(r,1) throughout 0.10 <= r <= 200.
    D_LOO < .75 min(r,1) on [.5,2], and D_LOO < .551 at r=1.
The narrower 0.28 to 13.86 interval in the December 15 manuscript follows
from comparison with the BEST fixed penalty. Here we compare directly with
the two endpoints. No claim is made that the sufficient interval is maximal.
The optional numerical illustrations are not used to prove the inequalities.

Proof outline. Put t = X/p, X ~ noncentral chi squared(p, p*r), p=57.
In Appendix C.4 notation, q=h_1, k=h_3-q*h_2, L=t*(q*q+k/2)-2*q.
Then D_LOO - 1 = E[L(t)], D_LOO - r = E[2 + L(t) - t].
1. Bound L by 0.007 pointwise. Check L' < 1 everywhere, and L' > 0 up to 216.
2. The noncentral chi squared is stochastically increasing in r. Indeed, its
   Poisson mixture adds pairs of independent squared standard normals as r
   rises. Thus D_LOO - r is decreasing. It suffices to bound it at 0 and 0.1.
3. For r <= 200, bound L on t <= 215 by L(215). A noncentral chi squared
   tail inequality combined with the uniform 0.007 bound makes E[L(t)] < 0.
4. Two polynomial upper bounds on L give explicit gains on [.5,2].
All numerical bounds in this certificate are checked with rational numbers
and outward rounding. Run without Python's -O flag to enable assertions.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

import sys
from math import isqrt
if not __debug__:
    raise RuntimeError("Run without -O; verification uses assert.")
from fractions import Fraction as F
from functools import lru_cache

J, K = 20, 4
P = (J - 1) * (K - 1)
GRID = tuple(map(F, ("0", ".01", ".03", ".1", ".3", "1", "3", "10", "30")))
U = tuple(v / (1 + v) for v in GRID) + (F(1),)  # infinity last
C, A = F(7, 1000), F(20000)
SCALE = 2**120


def exp_bounds(x):
    """Integer lower and upper bounds for SCALE * exp(-x)."""
    # For 0 <= y=x/2^40 <= 1, 1-y <= exp(-y) <= 1/(1+y).
    # Squaring 40 times preserves order. Round out at each operation.
    y = x / 2**40
    if not 0 <= y <= 1:
        raise ValueError("Exponent outside the verified range")
    lo = (SCALE * (1-y)) // 1
    hi = -((-SCALE / (1+y)) // 1)
    for _ in range(40):
        lo = lo*lo // SCALE
        hi = -((-hi*hi) // SCALE)
    return lo, hi


@lru_cache(None)
def endpoint(t):
    scores = [t*u*u - 2*u for u in U]
    best = min(scores)
    # Subtracting best changes no averaging weight. One exponential is 1.
    lo, hi = zip(*(exp_bounds(P*(s-best)/(2*K)) for s in scores))
    def moment(j, num, den):
        return sum(u**j * z for u, z in zip(U, num)) / sum(den)
    return (best, moment(1, lo, hi), moment(2, lo, hi),
            moment(1, hi, lo), moment(3, hi, lo))


def finite_range():
    # h_j'(t) = -p/(2K) Cov_w(u^j,u^2) <= 0. 
    # The coefficient of t in L(t) is nonnegative since h_3-h_1*h_2
    # is Cov_w(u,u^2). Hence this test covers the ENTIRE interval [a,b].
    pending = [(F(0), A)]
    leaves = 0
    while pending:
        a, b = pending.pop()
        _, _, _, h1a, h3a = endpoint(a)
        _, h1b, h2b, _, _ = endpoint(b)
        upper = b*(h1a**2 + 2*(h3a-h1b*h2b)/K) - 2*h1b
        if upper < C:
            leaves += 1
        else:
            if b-a < F(1, 10**12):
                raise ArithmeticError("Unable to certify this interval", a, b)
            mid = (a+b)/2
            pending.extend([(a, mid), (mid, b)])
    print("Certified [0, 20000] on", leaves, "closed subintervals.")


def tail():
    # For t >= A the minimum score is 0 at u=0. The weight denominator
    # is >= 1; h_1^2 <= h_2 and h_3 <= h_2. For each positive u,
    # t*exp(-p*s_u(t)/(2*K)) is decreasing for t >= 2*K/(p*u^2).
    if A*U[1] < 2 or A*P*U[1]**2 < 2*K:
        raise ArithmeticError("Tail monotonicity conditions failed")
    total = sum(u*u*exp_bounds(P*(A*u*u-2*u)/(2*K))[1] for u in U[1:])
    upper = (1+F(2,K))*A*total/SCALE
    if not upper < F(3, 10**6) < C:
        raise ArithmeticError("Tail test failed")
    print("Certified [20000, infinity): upper bound below 0.000003.")


def L_upper(t):
    """Rational upper bound for the pointwise loss difference vs separate."""
    _, qlo, hlo, qhi, ghi = endpoint(t)
    return -2*qlo + t*(qhi*qhi+(ghi-qlo*hlo)/2)


# h_j' = -c (h_{j+2} - h_j h_2), where c = p/(2K).
# q' = -c*k, k' = -c*tau, tau = h5-2*h3*h2-q*h4+2*q*h2**2.
# Hence L'=q**2+(2*c+1/2)*k-2*c*t*q*k-c*t*tau/2.
# h1,...,h5 decrease; bound each by its two endpoint enclosures.
@lru_cache(None)
def moments_at(t):
    scores=[t*u*u-2*u for u in U]
    best=min(scores)
    lo,hi=zip(*(exp_bounds(P*(score-best)/(2*K)) for score in scores))
    def moments(num,den):
        return [sum(z*u**j for u,z in zip(U,num)) / sum(den) for j in range(1,6)]
    return moments(lo,hi),moments(hi,lo)


def certify(a0,b0,positive=False):
    pending=[(F(a0),F(b0))]
    leaves=0
    c=F(57,8)
    while pending:
        a,b=pending.pop()
        x,y,z,d,e=moments_at(b)[0]
        X,Y,Z,D,E=moments_at(a)[1]
        kl=max(F(0),z-X*Y); ku=Z-x*y
        tl=e-2*Z*Y-X*D+2*x*y*y
        tu=E-2*z*y-x*d+2*X*Y*Y
        lower=x*x+(2*c+F(1,2))*kl-2*b*c*X*ku-max(b*tu,a*tu)*c/2
        upper=X*X+(2*c+F(1,2))*ku-2*a*c*x*kl-min(b*tl,a*tl)*c/2
        if (lower>0 or not positive) and upper<1:
            leaves+=1
        else:
            if b-a<F(1,10**9):
                raise ArithmeticError('Failure',float(a),float(b),float(lower),float(upper))
            mid=(a+b)/2
            pending.extend([(a,mid),(mid,b)])
    print('Certified',a0,b0,'on',leaves,'closed subintervals.',flush=True)


def derivative_tail():
    # tau = E_pi[(u-q)(u**2-h2)**2], so |tau| <= Var_pi(u**2) <= h2.
    # Both k and q**2 are <= h2. For t>=20000, tail() proved t*h2<2e-6.
    c = F(57,8)
    assert ((1+2*c+F(1,2))/A+c/2)*F(2,10**6) < 1


def density(t, exponent):
    """Enclose t**(exponent+1/2) * exp(-p*t/2)."""
    lo, hi = exp_bounds(P*t/2)
    sq = isqrt(t.numerator*SCALE**2//t.denominator)
    u = t**exponent/SCALE**2
    return lo*sq*u, hi*(sq+1)*u


def common_zero(n=1200):
    # At r=0 the estimation error is (1-q)Z. Thus D = E[t*(1-q(t))**2].
    # Size biasing t changes the density to chi squared(p+2)/p since E[t]=1.
    # Its unnormalized density t**28.5 exp(-57*t/2) has mode 1 on this mesh.
    # Bound the numerator from above, denominator from below. For t>=3,
    # the log density has slope at most -19; (1-q)**2 <= 1.
    l, h = density(F(0),28)
    num = den = 0
    for j in range(1,3*n+1):
        t = F(j,n)
        a, b = density(t,28)
        qlo = endpoint(t)[1]
        num += (max(h,b)*(1-qlo)**2*SCALE).__ceil__()
        den += (min(l,a)*SCALE).__floor__()
        l, h = a, b
    num += (h*n*SCALE/19).__ceil__()
    assert 0 < F(num,den) < F(16,1000)
    assert F(num,den) < F(1591,100000)
    print("At r=0 the upper enclosure is approximately", float(F(num,den)))


def series(t):
    # For r=1/10, noncentral density = positive constant times
    # t**27.5 exp(-p*t/2) times this increasing series (Poisson mixture).
    # After j=35 every remaining ratio is below 1/2 on [0,3].
    y = F(P**2,20)*t
    term = total = F(1)
    for j in range(1,36):
        term *= y/(j*(P+2*j-2))
        total += term
    assert y/(36*(P+70)) < F(1,2)
    return total, total+term


def common_tenth(n=380):
    # The function 2+L(t)-t is decreasing, and negative beyond t=3.
    # To prove a negative integral, the positive density normalization
    # cancels. For each interval bound the signed integrand from above.
    l, h = density(F(0),27)
    pl = F(1)
    upper = 0
    for j in range(1,n*3+1):
        a,b = F(j-1,n), F(j,n)
        L,H = density(b,27)
        dl,dh = min(l,L), max(h,H)
        if a < F(55,57) < b:
            dh = density(F(55,57),27)[1]
        Pl,Ph = series(b)
        f = 2+L_upper(a)-a
        upper += (f*(dh*Ph if f>0 else dl*pl)*SCALE).__ceil__()
        l,h,pl = L,H,Pl
    assert upper < 0 and 2+L_upper(F(3))-3 < 0
    print("Common weights: D_LOO < r for all r >= 0.10.")


def separate_200():
    # For every r <= 200, Chernoff's inequality with s=1-2a gives
    # Pr(t>215) <= s**(-p/2) exp(-p*a*(215-200/s)).
    # Replacing p/2 = 28.5 by 29 only raises the right side.
    t,a = F(215),F(1,64)
    s = 1-2*a
    upper_tail = F(exp_bounds(P*a*(t-200/s))[1],SCALE)/s**29
    b = L_upper(t)
    assert b < -F(106,1000000) and upper_tail < F(124,100000)
    assert b < 0 and b*(1-upper_tail)+C*upper_tail < 0
    print("Separate weights: D_LOO < 1 for all 0 <= r <= 200.")



def polynomials():
    """C.5: verify the two pointwise majorants; t is nonnegative."""
    pending = [(F(0), F(10))]
    leaves = 0
    while pending:
        a, z = pending.pop()
        _, _, _, q, g = endpoint(a)
        _, qq, h, _, _ = endpoint(z)
        upper = z*(q*q+(g-qq*h)/2)-2*qq
        d, e = a-F(3, 2), z-F(3, 2)
        low2 = F(0) if d <= 0 <= e else min(d**2, e**2)
        high2 = max(d**2, e**2)
        # Lower bound the quartic and linear functions on the whole interval.
        quartic = -F(609, 1000)+d/2-F(3, 10)*high2+F(3, 50)*low2**2
        line = -F(1, 4)+(a-3)/10
        if upper < min(quartic, line):
            leaves += 1
        else:
            if z-a < F(1, 10**10):
                raise ArithmeticError("No majorant at", a, z)
            m = (a+z)/2
            pending.extend([(a, m), (m, z)])

    # At t >= 10 both polynomials are increasing and above .007:
    # P'(x) = 1/2 + x*(.24*x^2-.6) for x=t-3/2 >= 17/2.
    x = F(17, 2)
    assert 6*x**2/25 > F(3, 5)
    assert -F(609, 1000)+x/2-F(3, 10)*x**2+F(3, 50)*x**4 > C
    assert -F(1, 4)+F(7, 10) > C
    print("Quartic and linear bounds:", leaves, "intervals plus the tail.")


def sizes():
    """Turn the pointwise bounds into strict, uniform gain statements."""
    def expected_bound(r):
        x = r-F(1, 2)
        v = 2*(1+2*r)/P
        w = 8*(1+3*r)/P**2
        m4 = x**4+6*x**2*v+4*x*w+3*v**2+48*(1+4*r)/P**3
        return F(391, 1000)+x/2-F(3, 10)*(x*x+v)+F(3, 50)*m4

    u0, u1, u2, u3, u4 = (F(1709901, 27436000), F(509819, 685900),
                           -F(7941, 36100), -F(9, 95), F(3, 50))

    def U(r):
        return u0+r*(u1+r*(u2+r*(u3+r*u4)))

    # Polynomials of degree at most four agreeing in five distinct places
    # are identical. The derivative is u1+2*u2*r+r^2*(3*u3+4*u4*r).
    assert all(U(F(i)) == expected_bound(F(i)) for i in range(5))
    assert u1 < F(3, 4) and u2 < 0 and u4 > 0 and 3*u3+4*u4 < 0
    assert U(F(1, 2)) < F(371, 1000) < F(3, 8)
    assert U(F(1)) < F(551, 1000) < F(5, 9)
    # The second majorant yields D < 3/4 + (r-2)/10 for r >= 1.
    base = F(J-1, P)
    assert base == F(1, 3)
    assert F(1, 8)/(base+F(1, 2)) == F(15, 100)
    assert (1-F(5, 9))/(1+base) == F(1, 3)
    assert F(16, 1000)/base == F(48, 1000)
    assert F(7, 1000)/(base+1) == F(525, 100000)
    print("D(r) < .75 min(r,1) on [.5,2]. At r=1, D(1) < .551.")
    print("Including common error: gain above 15% on [.5,2], above 1/3 at r=1.")
    print("Loss below 4.8% vs common, below .525% vs separate, for every r.")


def verify():
    finite_range()
    tail()
    certify(0,216,True)
    certify(216,20000)
    derivative_tail()
    common_zero()
    common_tenth()
    separate_200()
    polynomials()
    sizes()
    print("Verified for every r >= 0: D_LOO-r < .016 and D_LOO-1 < .007.")
    print("Verified strict improvement over both for 0.10 <= r <= 200.")


def illustrate():
    """Optional quadrature of the risk difference using both C.4 expressions."""
    import numpy as np
    from scipy.optimize import brentq, minimize_scalar
    from scipy.stats import ncx2
    from scipy.special import roots_legendre
    z,w = roots_legendre(220)
    u = np.array([float(x) for x in U])

    def difference(r, direct=False):
        m = P*r
        d = 16*np.sqrt(2*(P+2+2*m))
        a = max(0.,P+m-d)
        b = (P+m+2+d-a)/2
        x = a+b*(z+1)
        e = np.exp((P*u-0.5*x[:,None]*u**2)/K)
        pi = e/e.sum(axis=1,keepdims=True)
        q = pi@u
        if direct:
            f = (x*q**2-2*x*q)*ncx2.pdf(x,P,m)/P+2*r*q*ncx2.pdf(x,P+2,m)
        else:
            k = pi@(u**3)-q*(pi@(u**2))
            f = (x/P*(q*q+2*k/K)-2*q)*ncx2.pdf(x,P,m)
        return (f*w).sum()*b+max(1-r,0)

    print("\nNumerical illustrations only. Excess risk is D_LOO - min(1,r).")
    for left,right in [(0,1),(200,250),(4500,5200),(35000,45000)]:
        roots = [brentq(difference,left,right,args=(flag,)) for flag in [False,True]]
        print("Crossing (Stein, direct):", *roots)
    high = minimize_scalar(lambda t:-difference(t),bounds=(300,3000),method='bounded')
    for r in [0,0.1,0.5,1,2,16,100,200,high.x,6000]:
        print("r = %11.5g: %+.10g %+.10g" % (r,difference(r),difference(r,True)))


if __name__ == "__main__":
    verify()
    if "--numbers" in sys.argv:
        illustrate()

