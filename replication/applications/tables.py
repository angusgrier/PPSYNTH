"""Assemble Tables 2, E.1 and Figure 5 from the application results."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CASES = {"germany": "Germany", "quebec": "Quebec", "bolivia_4_aggregate": "Bolivia"}


def assemble(folder, mode):
    small, large = [folder / f"{mode}{n}" for n in (10, 17)]
    out = folder / mode
    out.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.3), layout="constrained")
    summary = pd.read_csv(small / "summary.csv").set_index("specification")
    all_stats, all_effects = [], []
    for ax, (key, label) in zip(axes, CASES.items()):
        stats, effects = [], []
        for run in [small, large]:
            stats.append(pd.read_csv(run / key / "inference.csv").set_index("statistic"))
            effects.append(pd.read_csv(run / key / "effects.csv").set_index("outcome"))
        t = stats[0].copy()
        t.loc[["joint_mean", "joint_max"], "value"] = np.nan
        all_stats.append(t.rename(columns={"value": "RMSPE_ratio"}).assign(application=label))
        e = pd.DataFrame(index=effects[0].index)
        e["application"] = label
        for n, s, fx in zip([10, 17], stats, effects):
            e[f"effect_{n}"] = fx["mean_gap"]
            e[f"rank_{n}"] = s["rank"]
            e[f"p_{n}"] = s["p"]
        e["scaled_change"] = (e.effect_17-e.effect_10).abs() / effects[0].pre_RMSPE
        all_effects.append(e)
        mass = pd.read_csv(small / key / "penalties.csv")
        labels = [f"{x:g}" if np.isfinite(x) else "∞" for x in mass["lambda"]]
        ax.bar(np.arange(len(labels)), mass.weight, color="#166686")
        ax.set_xticks(np.arange(len(labels)), labels, rotation=50)
        ax.set_title(f"{label}: {summary.loc[key, 'pooling_pct']:.1f}% pooling")
        ax.set_xlabel("Penalty")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Averaging weight")
    fig.savefig(out / "figure5.pdf")
    plt.close(fig)
    pd.concat(all_stats).to_csv(out / "table2.csv")
    pd.concat(all_effects).to_csv(out / "tableE1.csv")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true", help="Read full refits instead of saved weights")
    parser.add_argument("--output", type=Path, default=HERE / "output")
    args = parser.parse_args()
    print(assemble(args.output, "grid" if args.refit else "saved"))
