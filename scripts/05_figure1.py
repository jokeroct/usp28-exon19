"""Step 5: draw Figure 1 from results/04_sample_psi.csv (same data as step 4's figure, cleaner styling).

Output: figures/fig1_trajectories.png/.pdf
"""
import importlib
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

sys.path.insert(0, "scripts")
step4 = importlib.import_module("04_main_analysis")  # reuse STAGES, ORGANS, MIN_READS
STAGES, ORGANS, MIN_READS = step4.STAGES, step4.ORGANS, step4.MIN_READS

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
POINT, BAR, PRENATAL_BG = "#257de0", "#a9c8ee", "#f4f4f4"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": INK2,
    "pdf.fonttype": 42,
})


def main():
    d = pd.read_csv("results/04_sample_psi.csv")
    d = d[d["n"] >= MIN_READS]
    rng = np.random.default_rng(2026)
    birth = STAGES.index("newborn") - 0.5
    ticks = ("4wpc", "10wpc", "16wpc", "infant", "teenager", "senior")
    labels = ("4 wpc", "10 wpc", "16 wpc", "infant", "teenager", "senior")

    fig, axes = plt.subplots(2, 4, figsize=(11, 5.6), sharey=True, sharex=True)
    for ax, organ in zip(axes.flat, ORGANS):
        s = d[d["tissue"] == organ]
        x = s["stage_rank"] + rng.uniform(-0.18, 0.18, len(s))
        ax.axvspan(-0.6, birth, color=PRENATAL_BG, zorder=0, lw=0)
        ax.axvline(birth, color=INK2, ls=(0, (3, 2)), lw=0.8, zorder=1)
        ax.vlines(x, s["psi_lo"], s["psi_hi"], color=BAR, lw=1.2, zorder=2)
        ax.plot(x, s["psi"], "o", ms=4.5, color=POINT, mec="white", mew=0.8, zorder=3)
        ax.set_title(f"{organ}", loc="left", fontsize=10, fontweight="bold")
        ax.text(1, 1.02, f"n = {len(s)}", transform=ax.transAxes, ha="right", va="bottom",
                fontsize=8, color=INK2)
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlim(-0.6, len(STAGES) - 0.4)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=2.5, width=0.6)
        ax.set_xticks([STAGES.index(t) for t in ticks])
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.5)
    axes[1, 0].text(birth - 0.3, 0.95, "prenatal", ha="right", va="top", fontsize=7.5, color=INK2)
    axes[1, 0].text(birth + 0.3, 0.95, "postnatal", ha="left", va="top", fontsize=7.5, color=INK2)
    axes[0, 3].tick_params(labelbottom=True)  # panel below it is the key
    for ax in axes[:, 0]:
        ax.set_ylabel("Exon 19 inclusion (PSI)")

    key = axes.flat[-1]
    key.axis("off")
    key.legend(handles=[
        Line2D([], [], marker="o", ls="", ms=5, color=POINT, mec="white", label="one sample"),
        Line2D([], [], color=BAR, lw=1.5, label="95% Jeffreys interval"),
        Line2D([], [], color=INK2, ls=(0, (3, 2)), lw=0.8, label="birth"),
        plt.Rectangle((0, 0), 1, 1, color=PRENATAL_BG, label="prenatal period"),
    ], loc="center left", frameon=False, fontsize=8.5,
        title=f"Samples with ≥ {MIN_READS} reads", title_fontsize=8.5)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"figures/fig1_trajectories.{ext}", dpi=300)


if __name__ == "__main__":
    main()
