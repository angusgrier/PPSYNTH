"""German reunification: Table 2 of Meet Me in the Middle."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
try:
    import ppsynth_fast as engine
except ModuleNotFoundError as error:
    if error.name != "numba":
        raise
    import ppsynth_core as engine


def main(inference=False):
    data = pd.read_stata(ROOT / "germany_panel.dta", convert_categoricals=False)
    data = data.loc[data.year <= 1996]
    names = ["proprights", "money", "inttrade", "regulation", "csh_g"]
    panels = [data.pivot(index="year", columns="id", values=k).sort_index() for k in names]
    treated = [p[8].to_numpy(dtype=float) for p in panels]
    donors = [p.drop(columns=8).to_numpy(dtype=float) for p in panels]
    t0 = int((panels[0].index < 1990).sum())
    print(f"Fitting {engine.__name__} on 1970–1996", flush=True)
    if inference:
        test = engine.placebo_inference(treated, donors, t0, outcome_names=names, verbose=True)
        fit = test["treated_fit"]
        p = np.r_[test["p_outcome"], test["p_joint_mean"], test["p_joint_max"]]
        print(pd.Series(p, index=names + ["joint mean", "joint max"]).round(3))
        np.testing.assert_allclose(21 * p, [2, 5, 20, 6, 6, 4, 8])
    else:
        fit = engine.fit_ppsynth(treated, donors, T0=t0, outcome_names=names)
    print(f"Realized pooling: {fit['realized_pooling']:.1f}%")
    print(pd.DataFrame({"mean gap 1990–96": fit["tau"]}, index=names))
    np.testing.assert_allclose(fit["realized_pooling"], 16.13, atol=.01)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inference", action="store_true", help="Refit all 20 placebos")
    main(parser.parse_args().inference)
