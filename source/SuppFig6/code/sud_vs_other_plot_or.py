from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

r = pd.read_csv(TABLE_OUT / "fisher_results.tsv", sep="\t")
r = r[r.direction.eq("combined")].set_index(["study", "disease", "target"])
order = [
    ("Rexach2024", "AD"),
    ("Rexach2024", "bvFTD"),
    ("Rexach2024", "PSP"),
    ("SCZ2024", "SCZ"),
    ("Bipolar2022", "BD"),
    ("MDD2025", "MDD"),
]
labels = [
    "AD\nRexach INS",
    "bvFTD\nRexach INS",
    "PSP\nRexach INS",
    "SCZ\nSCZ2024 PFC",
    "BD\nBipolar2022 sACC",
    "MDD\nMDD2025 sACC",
]
targets = ["All emVar-mapped", "Pleiotropic", "Alcohol-specific", "Smoking-specific"]
colors = ["#4c849f", "#ab83b5", "#c78645", "#55a38a"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "pdf.fonttype": 42})
fig, ax = plt.subplots(figsize=(15, 9))
offsets = np.linspace(-0.27, 0.27, 4)
high = max(float(r.loc[(*key, t), "CI95_high"]) for key in order for t in targets)
assert np.isfinite(high)
pad = high * 0.055
for t, color, offset in zip(targets, colors, offsets):
    rows = [r.loc[(*key, t)] for key in order]
    means = np.array([row.conditional_OR for row in rows])
    lows = np.array([row.CI95_low for row in rows])
    highs = np.array([row.CI95_high for row in rows])
    x = np.arange(6) + offset
    ax.errorbar(
        x,
        means,
        yerr=[means - lows, highs - means],
        fmt="o",
        color=color,
        markersize=8,
        elinewidth=2,
        capsize=0,
        label=t,
    )
    for xi, row, hi in zip(x, rows, highs):
        if row.q_BH_selected_30 < 0.05:
            ax.text(
                xi,
                hi + pad * 0.25,
                "*",
                ha="center",
                va="bottom",
                color=color,
                fontsize=24,
                weight="bold",
            )
ax.axhline(1, color="#444", lw=1.5)
ax.set_ylim(0, high + pad * 2.2)
ax.set_xlim(-0.6, 5.6)
ax.set_xticks(range(6), labels)
ax.set_ylabel("Odds ratio (95% CI)")
ax.grid(axis="y", color="#ddd", ls=(0, (3, 4)))
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(
    loc="lower center",
    bbox_to_anchor=(0.5, 1.07),
    ncol=2,
    frameon=False,
    columnspacing=2.4,
    fontsize=15,
)
fig.suptitle("MPRA gene sets vs. disease DEGs", fontsize=25, weight="bold", y=0.96)
fig.subplots_adjust(left=0.09, right=0.985, bottom=0.24, top=0.70)
fig.text(
    0.02,
    0.035,
    "Conditional Fisher OR; two-sided exact 95% CI. * BH q < 0.05 across the existing 30-test family (6 disease sets × 5 targets).\nAll signs pooled; source FDR < 0.05, no effect-size cutoff. Cannabis-specific omitted from display only; BH values unchanged.\nRexach: INS only, pooled LME proxy background. SCZ: PFC. Bipolar/MDD: sACC bulk; Bipolar uses inferred input background.",
    fontsize=10.5,
    linespacing=1.5,
)
for ext in ["png", "pdf"]:
    fig.savefig(
        OUT / f"OR_four_studies_combined.{ext}",
        dpi=180,
        bbox_inches="tight",
        facecolor="white",
    )
plt.close(fig)
