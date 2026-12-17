"""Check the two outcome example in Appendix C.3 (standard library only)."""

from itertools import product
from math import exp, inf, isclose
from statistics import mean


def main():
    periods = 4
    grid = (0, .01, .03, .1, .3, 1, 3, 10, 30, inf)
    kept = [2 / (2 + penalty) for penalty in grid]
    q = [(1 - s) ** 2 for s in kept]
    weights = [exp(-periods * score / (2 * mean(q))) for score in q]
    a = sum(w * s for w, s in zip(weights, kept)) / sum(weights)

    # Both outcomes have opposite signs, so the two squared errors coincide.
    # The pretreatment error persists over time. The future error is independent.
    beta = .3
    errors = (-.25, .25)
    b, n = 2 * beta**2, 2 * errors[0]**2
    print(f"A_4 = {a:.6f}")
    for name, s in (("LOO average", a), ("Separate", 1), ("Common", 0)):
        risk = n + (1 - s) ** 2 * b + s**2 * n
        exact_mean = mean(
            2 * (beta + future - s * (beta + past)) ** 2
            for past, future in product(errors, repeat=2)
        )
        if not isclose(risk, exact_mean):
            raise ArithmeticError("Enumeration and risk formula disagree")
        print(f"{name}: {risk:.6f}")


if __name__ == "__main__":
    main()
