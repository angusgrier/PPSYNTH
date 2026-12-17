"""Reproduce Germany, Quebec and Bolivia, including the investment sensitivity exercise."""
import argparse
import csv
import os
from pathlib import Path
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import ppsynth_core as core

DEFAULT = core.LAM_GRID_DEFAULT
positive = DEFAULT[1:-1]
REFINED = np.sort(np.r_[DEFAULT, np.sqrt(positive[:-1] * positive[1:])])
# Name, data file, number of pretreatment years, outcomes, method
CASES = [
    ("germany", "germany", 20, ["proprights", "money", "inttrade", "regulation", "csh_g"], "aggregate"),
    ("quebec", "quebec", 16, ["rgdppc", "govshare"], "aggregate"),
    ("bolivia_4_aggregate", "bolivia", 26, ["rgdppc", "infmort", "csh_i", "hc"], "aggregate"),
    ("bolivia_3_aggregate", "bolivia", 26, ["rgdppc", "infmort", "hc"], "aggregate"),
    ("bolivia_4_cv", "bolivia", 26, ["rgdppc", "infmort", "csh_i", "hc"], "cv"),
    ("bolivia_3_cv", "bolivia", 26, ["rgdppc", "infmort", "hc"], "cv"),
]


def panel(name, outcomes):
    if name == "germany":
        import pandas as pd
        df = pd.read_stata(HERE.parents[1] / "germany_panel.dta", convert_categoricals=False)
        ids = [8] + sorted(set(df["id"]) - {8})
        countries = df.groupby("id")["country"].first()
        years = sorted(df.year.unique())
        values = [df.pivot(index="year", columns="id", values=k).loc[years, ids]
                  for k in outcomes]
        return list(countries.loc[ids]), years, np.array(values, dtype=float)
    with (HERE / (name + ".csv")).open(newline="") as f:
        rows = list(csv.DictReader(f))
    units = list(dict.fromkeys(r["unit"] for r in rows))
    years = sorted({int(r["year"]) for r in rows})
    data = {(r["unit"], int(r["year"])): r for r in rows}
    if len(data) != len(rows) or units[0].lower() != name:
        raise ValueError("Check panel keys and treated unit.")
    y = np.array([[[float(data[u, t][k]) for u in units] for t in years] for k in outcomes])
    return units, years, y


def donors(i, n):
    # As in placebo_inference(), append the actual treated unit to each placebo pool.
    return [j for j in range(1, n) if j != i] + ([0] if i else [])


def fit(y, t0, method, grid):
    engine = core
    if len(grid) == len(DEFAULT):
        try:
            import ppsynth_fast as engine
        except ModuleNotFoundError as e:
            if e.name != "numba":
                raise
    weights = []
    for i in range(y.shape[2]):
        print(f"  {engine.__name__}: unit {i+1}/{y.shape[2]}", flush=True)
        tr = list(y[:, :, i])
        dn = list(y[:, :, donors(i, y.shape[2])])
        result = engine.fit_ppsynth(tr, dn, t0, method=method, lam_grid=grid)
        weights.append(result["gamma"])
        if i == 0:
            separate = result["gamma_path"][0].T
            mass = result["agg_mass"] if method == "aggregate" else (grid == result["lam"]).astype(float)
    return np.array(weights), separate, mass


def write(out, name, columns, rows):
    with (out / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)


def report(y, units, years, outcomes, t0, grid, weights, separate, mass, out):
    n = len(units)
    np.testing.assert_allclose(weights.sum(axis=1), 1, atol=1e-8)
    np.testing.assert_allclose(mass.sum(), 1, atol=1e-8)
    if weights.min() < -1e-9 or mass.min() < 0:
        raise ValueError("Negative weights")
    out.mkdir(parents=True, exist_ok=True)
    gaps = np.stack([y[:, :, i] - np.einsum("ktj,jk->kt", y[:, :, donors(i, n)], w)
                     for i, w in enumerate(weights)])
    # Germany: Table 2 uses 1990-96; E.1 ranks use that same window.
    # E.1 mean gaps use the full 1990-2004 panel, as do the archived fits.
    stop = years.index(1996) + 1 if units[0] == "Germany" else len(years)
    ratios = np.stack([core._rmspe_stats({"att_path": g[:, :stop]}, t0) for g in gaps])
    z = (ratios - ratios.mean(axis=0)) / (ratios.std(axis=0) + 1e-12)
    stats = np.column_stack((ratios, z.mean(axis=1), z.max(axis=1)))
    ranks = 1 + (stats[1:] >= stats[0]).sum(axis=0)
    pre = np.sqrt(np.mean(gaps[0, :, :t0] ** 2, axis=1))
    effects = gaps[0, :, t0:].mean(axis=1)
    synthetic = y[:, :, 0] - gaps[0]

    def dispersion(w):
        return np.linalg.norm(w - w.mean(axis=1, keepdims=True))

    pool = 100 * (1 - dispersion(weights[0]) / dispersion(separate))
    income = last = ""
    if outcomes[0] == "rgdppc":
        income = 100 * effects[0] / synthetic[0, t0:].mean()
        last = 100 * gaps[0, 0, -1] / synthetic[0, -1]
    labels = outcomes + ["joint_mean", "joint_max"]
    write(out, "inference", ["statistic", "value", "rank", "p"],
          zip(labels, stats[0], ranks, ranks / n))
    write(out, "placebos", ["unit", *labels], ([u, *row] for u, row in zip(units, stats)))
    write(out, "donor_weights", ["donor", *outcomes],
          ([u, *row] for u, row in zip(units[1:], weights[0])))
    write(out, "penalties", ["lambda", "weight"], zip(grid, mass))
    write(out, "effects", ["outcome", "mean_gap", "pre_RMSPE", "mean_gap_rank_window"],
          zip(outcomes, effects, pre, gaps[0, :, t0:stop].mean(axis=1)))
    write(out, "paths", ["outcome", "year", "actual", "synthetic", "gap"],
          ([name, yr, y[k,t,0], synthetic[k,t], gaps[0,k,t]]
           for k, name in enumerate(outcomes) for t, yr in enumerate(years)))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(outcomes), 1, figsize=(7, 2.3*len(outcomes)), layout="constrained")
    for ax, k, gap in zip(axes, outcomes, gaps[0]):
        ax.axhline(0, color="0.6", lw=0.8)
        ax.axvline(years[t0] - 0.5, color="0.4", linestyle="--")
        ax.plot(years, gap, color="#006174")
        ax.set_title(k, loc="left")
    fig.suptitle(f"{units[0]}: actual minus synthetic")
    fig.savefig(out / "gaps.pdf")
    plt.close(fig)
    print(f"  Pooling: {pool:.1f}%; ranks: {ranks}" +
          (f"; income gap: {income:.2f}%" if income != "" else ""))
    return [pool, effects[0], income, last, pre[0], ranks[0], ranks[0]/n, *list(ranks[-2:]/n)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-saved", action="store_true", help="Rebuild results from saved donor weights")
    parser.add_argument("--refined", action="store_true", help="Refit all three main applications with 17 penalties")
    parser.add_argument("--output", type=Path, default=HERE / "output")
    args = parser.parse_args()
    grid = REFINED if args.refined else DEFAULT
    out = args.output / (("saved" if args.from_saved else "grid") + str(len(grid)))
    summary = []
    for key, name, t0, outcomes, method in (CASES[:3] if args.refined else CASES):
        print(key, flush=True)
        units, years, y = panel(name, outcomes)
        if args.from_saved:
            with np.load(HERE / f"reference{len(grid)}.npz", allow_pickle=False) as f:
                values = [f[key + "_" + field] for field in ("weights", "separate", "mass")]
        else:
            values = fit(y, t0, method, grid)
        row = report(y, units, years, outcomes, t0, grid, *values, out / key)
        summary.append([key, *row])
    write(out, "summary", ["specification", "pooling_pct", "first_outcome_gap", "income_gap_pct",
                           "last_income_gap_pct", "first_outcome_pre_RMSPE", "first_outcome_rank", "first_outcome_p",
                           "joint_mean_p", "joint_max_p"], summary)


if __name__ == "__main__":
    main()
