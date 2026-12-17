"""Rebuild Table 1, Figures 3, 4 and E.1, and the simulation comparisons."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def load(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 48 or len({r['cell'] for r in rows}) != 48:
        raise ValueError("Expected all 48 distinct designs. For a short run use --reps rather than --cell.")
    return {name: np.array([float(r[name]) for r in rows]) for name in rows[0] if name != "cell"}


def tables(d, out):
    similar, dissimilar = d['c'] < .30, d['c'] >= 1.5
    interior = ~(similar | dissimilar)
    groups = [similar, interior, dissimilar]
    counts = [int(mask.sum()) for mask in groups]
    if counts != [12, 24, 12]:
        raise ValueError(f"Unexpected group counts {counts}")
    a, s, c = d['averaged'], d['separate'], d['common']
    labels = ['Concatenated common weights', 'Separate weights', 'Less accurate of the two']
    with (out / 'table1.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['Procedure', 'Similar weights', 'Interior', 'Dissimilar weights', 'Mean', 'Maximum'])
        for label, x in zip(labels, [c, s, np.maximum(s, c)]):
            diff = 100 * (x / a - 1)
            stats = [diff[m].mean() for m in groups] + [diff.mean(), diff.max()]
            writer.writerow([label, *[f"{v:.1f}" for v in stats]])
            print(f"{label}: " + "  ".join(f"{v:.1f}" for v in stats))
    print("Wins against both in interior:", ((a < np.minimum(s, c)) & interior).sum(), "/ 24")
    for suffix in ["", "17"]:
        best = np.minimum(d['common'+suffix], d['separate'+suffix])
        gap = 100 * (d['averaged'+suffix] / best - 1)
        wins = (d['averaged'+suffix] < d['cv'+suffix]).sum()
        print(f"Grid {suffix or '10'}: vs better endpoint, mean {gap.mean():.3f}%, "
              f"max {gap.max():.3f}%; wins against holdout CV {wins}/48.")
    change = 100 * np.abs(d['averaged17'] / a - 1)
    paired = d['seed'] == d['seed17']
    for label, x in [('All designs', change), ('Same draws', change[paired])]:
        print(f"{label} (n={len(x)}): median absolute change {np.median(x):.3f}%, max {x.max():.3f}%.")
    print("Averaged index beats concatenation:", (d['index'] < c).sum(), "/ 48")
    for k in [4, 8]:
        mask = (d["K"] == k) & (d['rho'] == 1) & (d['sigma'] == .5) & (d['c'] == 0)
        excess = 100 * (d['index'][mask] / c[mask] - 1)
        print(f"Index vs concatenation, common factors, c=0, sigma=0.5, K={k}: {excess.item():.1f}%.")
    best = np.minimum.reduce([s, c, a, d['oracle'], d['cv']])
    i = np.argmax(d['index'] / best)
    print(f"Largest relative index shortfall: {d['index'][i]:.3f} vs best {best[i]:.3f}.")


def figures(d, out):
    baseline = (d['K'] == 4) & (d['rho'] == 0) & (d['sigma'] == .5)
    styles = [('separate', 'Separate weights', '--'), ('common', 'Concatenated common weights', '-.'),
              ('oracle', 'Best fixed penalty', ':'), ('cv', 'Holdout CV', '--'),
              ('averaged', 'LOO average', '-')]
    fig, axes = plt.subplots(3, 1, figsize=(7, 10))
    for ax, t in zip(axes, [15, 8, 5]):
        i = np.flatnonzero(baseline & (d['T0'] == t))
        i = i[np.argsort(d['correlation'][i])]
        x = d['correlation'][i]
        for key, name, style in styles:
            y = d[key][i]
            band = 1.96 * d[key+'_se'][i]
            line, = ax.plot(x, y, style, marker='o', ms=4, label=name)
            ax.fill_between(x, y-band, y+band, color=line.get_color(), alpha=.10, lw=0)
        ax.set(title=f'Pretreatment periods: {t}', ylabel='RMSE', xlabel='Donor structure correlation')
        ax.grid(alpha=.18)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower center', ncol=2, frameon=False)
    fig.tight_layout(rect=[0, .085, 1, 1])
    fig.savefig(out / 'figure3.png', dpi=200)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(11, 5.5), sharey='row', layout='constrained')
    weights = [k for k in d if k.startswith("weight_")]
    ticklabels = [k.split('_')[1].replace('inf', '∞') for k in weights]
    for axes_row, c, label in zip(axes, [0, 2.5], ['Common', 'Dissimilar']):
        for ax, t in zip(axes_row, [8, 15, 30]):
            mask = baseline & (d['T0'] == t) & (d['c'] == c)
            ax.bar(range(10), [d[k][mask].item() for k in weights])
            ax.set_xticks(range(10), ticklabels, rotation=50)
            ax.set(title=f'$T_0 = {t}$', xlabel='Pooling penalty λ')
            ax.axhline(.1, color='steelblue', linestyle=':', linewidth=1)
        axes_row[0].set_ylabel(label+' donor structure\nAveraging weight')
    fig.savefig(out / 'figure4.png', dpi=200)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5, 5), layout='constrained')
    lo = min(d['averaged'].min(), d['averaged17'].min()) - .01
    hi = max(d['averaged'].max(), d['averaged17'].max()) + .01
    ax.plot([lo, hi], [lo, hi], '--', color='gray')
    paired = d['seed'] == d['seed17']
    for mask, name in [(paired, 'Same draws'), (~paired, 'Different draws')]:
        if mask.any():
            ax.scatter(d['averaged'][mask], d['averaged17'][mask], s=20, label=name)
    ax.set(aspect='equal', xlabel='RMSE: 10 penalties', ylabel='RMSE: 17 penalties')
    ax.legend(frameon=False)
    fig.savefig(out / 'figureE1.png', dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE / "designs.csv")
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    data = load(args.input)
    print(f"Replications per design: {int(data['n'].min())} to {int(data['n'].max())}")
    tables(data, args.out)
    figures(data, args.out)
