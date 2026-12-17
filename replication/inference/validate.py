"""Appendix F: inspect the archived rejection rates or rerun all 2,000 panels."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))  # PPSYNTH Python modules
OUTPUT = HERE / "output"
COUNTS = {"null": 1000, "spread": 500, "single": 500}
TESTS = ("y1", "y2", "y3", "y4", "joint_max", "joint_mean")
FIELDS = ("design", "replications", "alpha", *TESTS)
SEED_BASE = {"null": 7_000_000, "spread": 8_000_000, "single": 9_000_000}
N, T0, T1, K, R, C, SIGMA, RHO, PHI = 20, 15, 8, 4, 2, 0.30, 0.5, 0.0, 0.7


def make_panel_exchangeable(rng):
    """Draw the loadings of all 21 units from the same distribution."""
    resemb = rng.uniform(0.0, 1.0, size=(N + 1, R))
    dev = rng.normal(0.0, 1.0, size=(N + 1, K, R)) * 0.35
    resemb_k = resemb[:, None, :] + C * dev
    T = T0 + T1

    def ar(shocks):
        f = np.zeros_like(shocks)
        for t in range(shocks.shape[0]):
            f[t] = PHI * (f[t - 1] if t > 0 else 0) + shocks[t]
        return f

    common = ar(rng.normal(0, 1.0, size=(T, R)))
    F = np.empty((K, T, R))
    for k in range(K):
        own = ar(rng.normal(0, 1.0, size=(T, R)))
        F[k] = np.sqrt(RHO) * common + np.sqrt(1.0 - RHO) * own
    eps = rng.normal(0, SIGMA, size=(N + 1, K, T))
    Y = np.einsum("ikr,ktr->ikt", resemb_k, F) + eps       # (N+1, K, T)
    return Y


def one_rep(mode, i):
    rng = np.random.default_rng(SEED_BASE[mode] + i)
    Y = make_panel_exchangeable(rng)
    Y_tr = [Y[0, k, :].copy() for k in range(K)]
    Y_dn = [Y[1:, k, :].T.copy() for k in range(K)]        # (T, N)
    if mode != "null":
        for k in range(K):
            sd_k = Y_tr[k][:T0].std()
            if mode == "spread":
                Y_tr[k][T0:] += 0.5 * sd_k
            elif mode == "single" and k == 0:
                Y_tr[k][T0:] += 1.0 * sd_k
    from ppsynth_fast import placebo_inference
    inf = placebo_inference(Y_tr, Y_dn, T0, method="aggregate",
                             outcome_names=[f"y{k+1}" for k in range(K)])
    return [*np.asarray(inf["p_outcome"]).ravel(),
            float(inf["p_joint_max"]), float(inf["p_joint_mean"])]


def run_chunk(task):
    """Store each completed group separately so a long run can resume."""
    mode, start = task
    path = OUTPUT / f"{mode}_{start:04d}.csv"
    if not path.exists():
        pvalues = np.asarray([one_rep(mode, i) for i in range(start, start + 25)])
        tmp = path.with_suffix(".tmp")
        np.savetxt(tmp, pvalues, delimiter=",", header=",".join(TESTS), comments="")
        tmp.replace(path)
    chunk = np.loadtxt(path, delimiter=",", skiprows=1)
    if chunk.shape != (25, len(TESTS)) or not np.isin(
        chunk, np.arange(1, N + 2) / (N + 1)
    ).all():
        raise ValueError(f"Invalid placebo results in {path}")
    return chunk


def summarize(mode, pvalues):
    levels = (0.05, 0.10, 0.20) if mode == "null" else (0.05, 0.10)
    for alpha in levels:
        rates = np.mean(pvalues <= alpha + 1e-12, axis=0)
        yield [mode, len(pvalues), f"{alpha:.2f}", *(f"{v:.3f}" for v in rates)]


def rerun(jobs):
    try:
        import ppsynth_fast  # check dependencies before starting worker processes
    except ImportError as exc:
        raise SystemExit(f"Check the Python installation and install numba: {exc}") from exc
    OUTPUT.mkdir(exist_ok=True)
    results = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for mode, n in COUNTS.items():
            tasks = [(mode, start) for start in range(0, n, 25)]
            chunks = []
            for part in pool.map(run_chunk, tasks):
                chunks.append(part)
                print(f"{mode}: {25 * len(chunks)}/{n}", flush=True)
            results.extend(summarize(mode, np.vstack(chunks)))
    path = OUTPUT / "rejection_rates.csv"
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(FIELDS)
        writer.writerows(results)
    return path


def show(path):
    print(f"Rejection rates: {path.name}  (-- = not recorded)")
    print("design      n  alpha  target    " + "  ".join(f"{key:>10}" for key in TESTS))
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            mode, alpha = row["design"], float(row["alpha"])
            target = np.floor((N + 1) * alpha) / (N + 1)
            null = f"{target:.3f}" if mode == "null" else ""
            values = "  ".join(f"{row[key] or '--':>10}" for key in TESTS)
            print(f"{mode:6}   {row['replications']:>4}   {alpha:.2f}   {null:>5}    {values}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="simulate all three designs")
    parser.add_argument("--jobs", type=int, default=1, help="number of parallel workers")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    show(rerun(args.jobs) if args.rerun else HERE / "reported_rates.csv")
