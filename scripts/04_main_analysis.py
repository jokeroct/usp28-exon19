"""Step 4: the frozen analysis plan (docs/analysis_plan.md, tag plan-frozen).

Input:  results/02_exon19_counts.csv
Output: results/04_sample_psi.csv, results/04_tests.txt, figures/fig1_trajectories.png/.pdf
Run from the repo root: python scripts/04_main_analysis.py
"""
import os
import sys
from types import SimpleNamespace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit
from scipy.stats import beta as beta_dist, spearmanr
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(__file__))
from bbreg import BetaBinomialReg

K = 1.95          # SAJR length factor for this exon (step 2)
MIN_READS = 10    # plan: main cut-off
RNG = np.random.default_rng(2026)
STAGES = [f"{w}wpc" for w in (4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 18, 19, 20)] + [
    "newborn", "infant", "toddler", "school", "youngTeenager", "teenager", "oldTeenager",
    "youngAdult", "youngMidAge", "olderMidAge", "senior"]
ORGANS = ["Brain", "Cerebellum", "Heart", "Kidney", "Liver", "Ovary", "Testis"]
out_lines = []


def say(*a):
    line = " ".join(str(x) for x in a)
    print(line)
    out_lines.append(line)


def to_psi(p):
    """Raw inclusion fraction I/(I+E) -> PSI = I/(I + K*E)."""
    return p / (p + K * (1 - p))


def jeffreys(k, n, a=0.05):
    lo = np.where(k == 0, 0.0, beta_dist.ppf(a / 2, k + 0.5, n - k + 0.5))  # usual Jeffreys edge rule
    hi = np.where(k == n, 1.0, beta_dist.ppf(1 - a / 2, k + 0.5, n - k + 0.5))
    return lo, hi


def load(min_reads):
    d = pd.read_csv("results/02_exon19_counts.csv")
    d["stage"] = d["stage"].replace({"Senior": "senior"})
    assert set(d["stage"]) <= set(STAGES), set(d["stage"]) - set(STAGES)
    d["n"] = d["inclusion_reads"] + d["exclusion_reads"]
    d["postnatal"] = (~d["stage"].str.endswith("wpc")).astype(int)
    d["stage_rank"] = d["stage"].map({s: i for i, s in enumerate(STAGES)})
    return d[d["n"] >= min_reads].reset_index(drop=True)


def design(d, organ_terms=True, interaction=True, ref="Brain"):
    X = pd.DataFrame({"const": 1.0, "postnatal": d["postnatal"].astype(float)})
    if organ_terms:
        for o in sorted(set(d["tissue"]) - {ref}):
            X[o] = (d["tissue"] == o).astype(float)
            if interaction:
                X[f"{o}:postnatal"] = X[o] * d["postnatal"]
    return X


def psi_diff(res, x1, x0, draws=20000):
    """Fitted PSI at x1 minus x0, with 95% CI from draws of the parameter estimates."""
    b = RNG.multivariate_normal(res.params, res.cov_params(), draws)[:, :-1]
    diff = to_psi(expit(b @ x1)) - to_psi(expit(b @ x0))
    point = to_psi(expit(res.params[:-1] @ x1)) - to_psi(expit(res.params[:-1] @ x0))
    return point, np.percentile(diff, [2.5, 97.5])


def fit(d, X, family="betabinomial"):
    if family == "betabinomial":
        r = BetaBinomialReg(d["inclusion_reads"].values, d["n"].values, X.values).fit()
        names = list(X.columns) + ["log_s"]
        cov = r.cov_params()
        return SimpleNamespace(params=pd.Series(r.params, names), bse=pd.Series(r.bse, names),
                               pvalues=pd.Series(r.pvalues, names),
                               cov_params=lambda: cov, converged=r.mle_retvals["converged"])
    y = np.column_stack([d["inclusion_reads"], d["exclusion_reads"]])
    return sm.GLM(y, X, family=sm.families.Binomial()).fit()


def test1(d, family="betabinomial"):
    b = d[d["tissue"] == "Brain"]
    X = design(b, organ_terms=False)
    r = fit(b, X, family)
    if family == "betabinomial":
        pt, ci = psi_diff(r, np.array([1, 1.0]), np.array([1, 0.0]))
    else:
        pt, ci = np.nan, (np.nan, np.nan)
    return r, pt, ci, len(b)


def run_tests(d, label, family="betabinomial"):
    say(f"\n=== {label} (min reads {d['n'].min()} ; {family}) ===")
    # Test 1: brain, postnatal vs prenatal.
    r, pt, ci, nb = test1(d, family)
    assert getattr(r, "converged", True), "test 1 fit did not converge"
    say(f"Test 1 brain postnatal vs prenatal: n={nb}, logit coef {r.params['postnatal']:.3f} "
        f"(SE {r.bse['postnatal']:.3f}), p={r.pvalues['postnatal']:.2e}")
    if family == "betabinomial":
        say(f"   PSI difference {pt:.3f}, 95% CI {ci[0]:.3f} to {ci[1]:.3f}")
    # Test 2: organ x period, brain reference; organs need both periods.
    both = d.groupby("tissue")["postnatal"].nunique()
    keep = both[both == 2].index
    dropped = sorted(set(d["tissue"]) - set(keep))
    d2 = d[d["tissue"].isin(keep)].reset_index(drop=True)
    r2 = fit(d2, design(d2), family)
    assert getattr(r2, "converged", True), "test 2 fit did not converge"
    terms = [c for c in r2.params.index if c.endswith(":postnatal")]
    padj = multipletests(r2.pvalues[terms], method="holm")[1]
    say(f"Test 2 organ x period (brain reference), organs without both periods dropped: {dropped}")
    for t, pa in zip(terms, padj):
        say(f"   {t:22s} coef {r2.params[t]:+.3f} (SE {r2.bse[t]:.3f}) p={r2.pvalues[t]:.2e} Holm p={pa:.2e}")
    # Test 3: prenatal, organ term only; heart vs brain.
    d3 = d[d["postnatal"] == 0].reset_index(drop=True)
    X3 = design(d3, interaction=False).drop(columns="postnatal")
    r3 = fit(d3, X3, family)
    say(f"Test 3 prenatal heart vs brain: coef {r3.params['Heart']:+.3f} (SE {r3.bse['Heart']:.3f}), "
        f"p={r3.pvalues['Heart']:.2e}")
    if family == "betabinomial":
        xh = np.array([1.0 if c in ("const", "Heart") else 0.0 for c in X3.columns])
        xb = np.array([1.0 if c == "const" else 0.0 for c in X3.columns])
        pt3, ci3 = psi_diff(r3, xh, xb)
        say(f"   PSI difference heart - brain {pt3:.3f}, 95% CI {ci3[0]:.3f} to {ci3[1]:.3f}")
        say(f"   overdispersion s (test 2 model) = {np.exp(r2.params['log_s']):.1f}")
    return r2, d2


def main():
    os.makedirs("figures", exist_ok=True)
    d = load(MIN_READS)
    say(f"Samples with >= {MIN_READS} reads: {len(d)} of {len(load(0))}")
    say(d.groupby(["tissue", "postnatal"]).size().unstack().fillna(0).astype(int).to_string())

    # Per-sample PSI with Jeffreys 95% interval (on PSI scale).
    lo, hi = jeffreys(d["inclusion_reads"], d["n"])
    d["psi"] = to_psi(d["inclusion_reads"] / d["n"])
    d["psi_lo"], d["psi_hi"] = to_psi(lo), to_psi(hi)
    m = d["psi_app"].notna()
    say(f"Max |our PSI - app PSI| = {np.abs(d.loc[m, 'psi'] - d.loc[m, 'psi_app']).max():.2e} "
        f"({m.sum()} samples with app PSI)")
    d.to_csv("results/04_sample_psi.csv", index=False)

    r2, d2 = run_tests(d, "MAIN")

    # Secondary: prenatal brain PSI vs weeks post-conception.
    pb = d[(d["tissue"] == "Brain") & (d["postnatal"] == 0)]
    rho, p = spearmanr(pb["stage"].str.replace("wpc", "").astype(int), pb["psi"])
    say(f"\nSecondary: prenatal brain Spearman(PSI, wpc) rho={rho:.3f}, p={p:.2e}, n={len(pb)}")
    say("Median PSI by organ and period:")
    say(d.groupby(["tissue", "postnatal"])["psi"].median().unstack().round(3).to_string())

    # Sensitivity checks.
    run_tests(load(20), "SENSITIVITY: cut-off 20 reads")
    run_tests(d, "SENSITIVITY: binomial GLM", family="binomial")
    b = d[d["tissue"] == "Brain"]
    app = b.dropna(subset=["psi_app"])
    boot = [app.sample(frac=1, replace=True, random_state=RNG.integers(1 << 31)).groupby("postnatal")["psi_app"].mean().diff().iloc[-1]
            for _ in range(5000)]
    obs = app.groupby("postnatal")["psi_app"].mean().diff().iloc[-1]
    say(f"\n=== SENSITIVITY: app PSI, brain mean postnatal - prenatal ===\n"
        f"   {obs:.3f}, bootstrap 95% CI {np.nanpercentile(boot, 2.5):.3f} to {np.nanpercentile(boot, 97.5):.3f}, n={len(app)}")
    glm = fit(d2, design(d2), "binomial")
    cook = glm.get_influence().cooks_distance[0]
    infl = cook > 4 / len(d2)
    say(f"\n=== SENSITIVITY: drop {infl.sum()} high-influence samples (Cook's D > 4/n, binomial GLM) ===")
    say("   dropped:", ", ".join(d2.loc[infl, "sample"]))
    run_tests(d2[~infl].reset_index(drop=True), "SENSITIVITY: high-influence samples removed")

    with open("results/04_tests.txt", "w") as f:
        f.write("\n".join(out_lines) + "\n")

    # Figure 1: PSI by developmental stage, one panel per organ.
    fig, axes = plt.subplots(2, 4, figsize=(13, 6), sharey=True)
    birth = STAGES.index("newborn") - 0.5
    for ax, organ in zip(axes.flat, ORGANS):
        s = d[d["tissue"] == organ]
        x = s["stage_rank"] + RNG.uniform(-0.2, 0.2, len(s))
        ax.errorbar(x, s["psi"], yerr=[s["psi"] - s["psi_lo"], s["psi_hi"] - s["psi"]],
                    fmt="o", ms=3, color="#1f4e79", ecolor="#9db7d5", elinewidth=0.8)
        ax.axvline(birth, color="grey", ls="--", lw=0.8)
        ax.set_title(f"{organ} (n={len(s)})", fontsize=10)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xticks([STAGES.index(t) for t in ("4wpc", "10wpc", "20wpc", "infant", "youngAdult", "senior")])
        ax.set_xticklabels(["4 wpc", "10 wpc", "20 wpc", "infant", "young adult", "senior"],
                           rotation=45, ha="right", fontsize=8)
    axes.flat[-1].axis("off")
    for ax in axes[:, 0]:
        ax.set_ylabel("Exon 19 PSI")
    fig.suptitle(f"USP28 exon 19 inclusion across human development "
                 f"(samples with >= {MIN_READS} reads; bars: 95% Jeffreys interval; dashed line: birth)",
                 fontsize=10)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"figures/fig1_trajectories.{ext}", dpi=300)


if __name__ == "__main__":
    main()
