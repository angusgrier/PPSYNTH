"""Certificate for the equal curvature example (g=1, J=20, K=4).

Run with Python 3: python verify_grid.py. No external packages required.
Only integers and rational numbers enter the proof.

Write t=X/p, where X is the squared length of the observed differences
in noise units. Its expectation is 1+r, with r the limiting B/N.
The pooled fraction is u = lambda/(1+lambda), and s_u(t) = t*u^2 - 2*u.
Define h_j(t) as the weighted mean of u^j with weights proportional to
exp(-p*s_u(t)/(2*K)). The limiting risk, after subtracting the common
term and dividing by p, is 1 + E[L(t)], where

    L(t) = t * (h_1^2 + (2/K)*(h_3 - h_1*h_2)) - 2*h_1.

We verify L(t) - min_u s_u(t) < 59/1000 for EVERY t >= 0. Since the
expected minimum is no larger than the minimum expectation, the risk
is bounded by min_u [(1-u)^2 + r*u^2] + 59/1000. This is a bound on
limiting risk, not a finite sample or simulation result.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled (no -O or PYTHONOPTIMIZE).")

from fractions import Fraction as F
from functools import lru_cache

J, K = 20, 4
P = (J - 1) * (K - 1)
GRID = tuple(map(F, ("0", ".01", ".03", ".1", ".3", "1", "3", "10", "30")))
U = tuple(v / (1 + v) for v in GRID) + (F(1),)  # infinity last
C, A = F(59, 1000), F(20000)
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
    # h_j'(t) = -p/(2K) Cov_w(u^j,u^2) <= 0. Every score is nondecreasing.
    # The coefficient of t in L(t) is nonnegative since h_3-h_1*h_2
    # is Cov_w(u,u^2). Hence this test covers the ENTIRE interval [a,b].
    pending = [(F(0), A)]
    leaves = 0
    while pending:
        a, b = pending.pop()
        best_a, _, _, h1a, h3a = endpoint(a)
        _, h1b, h2b, _, _ = endpoint(b)
        upper = b*(h1a**2 + 2*(h3a-h1b*h2b)/K) - 2*h1b - best_a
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


def dominance():
    # Solve (1-u)^2 + r*u^2 + C < min(r,1) and join overlapping intervals.
    ranges = []
    for u in U[1:-1]:
        left, right = ((1-u)**2+C)/(1-u*u), (2*u-u*u-C)/(u*u)
        if left < right:
            ranges.append((left, right))
    ranges.sort()
    low, high = ranges[0]
    for left, right in ranges[1:]:
        if left >= high:
            raise ArithmeticError("Gap in the claimed range")
        high = max(high, right)
    if not low < F("0.28") < F("13.86") < high:
        raise ArithmeticError("Claimed interval is not covered")
    print("Sufficient open interval:", low, "< r <", high)
    print("This includes 0.28 <= r <= 13.86.")


if __name__ == "__main__":
    finite_range()
    tail()
    dominance()
