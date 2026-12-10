"""Step 6 (post hoc, added after review on 10 Dec 2026; not part of the frozen plan).

1. Within-fetal brain trend: Spearman(PSI, wpc) at the 20-read cut-off, and without 4-5 wpc.
2. Heart vs brain before birth at matched ages: prenatal age coverage per organ, and a
   beta-binomial model of prenatal heart + brain with stage fixed effects (shared stages only).
Output: results/06_posthoc_checks.txt
"""
import importlib
import sys

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import spearmanr

sys.path.insert(0, "scripts")
s4 = importlib.import_module("04_main_analysis")
from bbreg import BetaBinomialReg  # noqa: E402

out = []


def say(*a):
    out.append(" ".join(str(x) for x in a))
    print(*a)


def wpc(d):
    return d["stage"].str.replace("wpc", "").astype(int)


def fetal_trend(d, label):
    pb = d[(d["tissue"] == "Brain") & (d["postnatal"] == 0)].copy()
    pb["psi"] = s4.to_psi(pb["inclusion_reads"] / pb["n"])
    w = wpc(pb)
    rho, p = spearmanr(w, pb["psi"])
    say(f"{label}: rho={rho:.2f}, p={p:.1e}, n={len(pb)}, wpc {w.min()}-{w.max()}")


def main():
    say("=== 1. Within-fetal brain trend (Spearman PSI vs weeks post-conception) ===")
    d10, d20 = s4.load(10), s4.load(20)
    fetal_trend(d10, "primary, >=10 reads")
    fetal_trend(d20, ">=20 reads")
    fetal_trend(d10[~d10["stage"].isin(["4wpc", "5wpc"])], ">=10 reads, 4-5 wpc removed")

    say("\n=== 2. Prenatal heart vs brain ===")
    pre = d10[(d10["postnatal"] == 0) & d10["tissue"].isin(["Heart", "Brain"])].copy()
    pre["wpc"] = wpc(pre)
    for organ, g in pre.groupby("tissue"):
        counts = g["wpc"].value_counts().sort_index()
        say(f"{organ}: n={len(g)}, wpc {g['wpc'].min()}-{g['wpc'].max()}, median {g['wpc'].median():.0f}; "
            + ", ".join(f"{k}:{v}" for k, v in counts.items()))
    shared = sorted(set(pre.loc[pre.tissue == "Heart", "wpc"]) & set(pre.loc[pre.tissue == "Brain", "wpc"]))
    m = pre[pre["wpc"].isin(shared)].reset_index(drop=True)
    stages = pd.get_dummies(m["wpc"], prefix="w", drop_first=True, dtype=float)
    X = pd.concat([pd.Series(1.0, index=m.index, name="const"),
                   (m["tissue"] == "Heart").astype(float).rename("Heart"), stages], axis=1)
    res = BetaBinomialReg(m["inclusion_reads"], m["n"], X).fit()
    b, se = res.params[1], res.bse[1]
    say(f"Stage-adjusted model on {len(shared)} shared stages ({shared[0]}-{shared[-1]} wpc), n={len(m)}: "
        f"heart logit coef {b:+.2f} (SE {se:.2f}), p={res.pvalues[1]:.1e}")
    # PSI-scale difference averaged over the shared stages, 95% CI from parameter draws.
    rng = np.random.default_rng(2026)
    draws = rng.multivariate_normal(res.params, res.cov_params(), 20000)[:, :-1]
    rows = []
    for wk in shared:
        x = np.array([1.0, 0.0] + [1.0 if c == f"w_{wk}" else 0.0 for c in stages.columns])
        xh = x.copy()
        xh[1] = 1.0
        rows.append((xh, x))
    diff = lambda B: np.mean([s4.to_psi(expit(B @ xh)) - s4.to_psi(expit(B @ x)) for xh, x in rows], axis=0)
    lo, hi = np.percentile(diff(draws), [2.5, 97.5])
    say(f"Heart minus brain, fitted PSI averaged over shared stages: {diff(res.params[:-1]):.2f} "
        f"(95% CI {lo:.2f} to {hi:.2f})")

    with open("results/06_posthoc_checks.txt", "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
