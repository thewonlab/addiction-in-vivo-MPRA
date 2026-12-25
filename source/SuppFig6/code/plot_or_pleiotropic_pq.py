#!/usr/bin/env python3
"""Render pleiotropic-only ORs offline from SuppFig6 tables; preserve BH-30."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "tables/sud_vs_other"
OUT = ROOT / "plots/regenerated"
STEM = "OR_four_studies_combined_pleiotropic_pq"
r = pd.read_csv(BASE / "fisher_results.tsv", sep="\t")
r = r[r.direction.eq("combined")].copy()
assert len(r) == 30
p = np.array(
    [
        fisher_exact([[x.a, x.b], [x.c, x.d]], alternative="greater")[1]
        for x in r.itertuples()
    ]
)
assert np.allclose(p, r.p_enrichment, rtol=1e-9, atol=1e-15)
ix = np.argsort(p)
q_sorted = np.minimum.accumulate((p[ix] * len(p) / np.arange(1, len(p) + 1))[::-1])[
    ::-1
].clip(0, 1)
q = np.empty(len(p))
q[ix] = q_sorted
assert np.allclose(q, r.q_BH_selected_30, rtol=1e-9, atol=1e-15)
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
s = (
    r[r.target.eq("Pleiotropic")]
    .set_index(["study", "disease"])
    .loc[order]
    .reset_index()
)
assert len(s) == 6
s["p_annotation"] = s.p_enrichment.map(lambda x: f"p = {x:.4g}")
s["q_annotation"] = s.q_BH_selected_30.map(lambda x: f"q = {x:.4g}")
s.to_csv(BASE / f"{STEM}.tsv", sep="\t", index=False)
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)
fig, ax = plt.subplots(figsize=(12, 7))
x = np.arange(6)
means = s.conditional_OR.to_numpy()
lows = s.CI95_low.to_numpy()
highs = s.CI95_high.to_numpy()
ax.errorbar(
    x,
    means,
    yerr=[means - lows, highs - means],
    fmt="o",
    color="#ab83b5",
    markersize=8,
    elinewidth=2,
    capsize=4,
)
for i, row in s.iterrows():
    ax.annotate(
        row.p_annotation + "\n" + row.q_annotation,
        (i, row.CI95_high),
        xytext=(0, 10),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=11,
        linespacing=1.4,
    )
ax.axhline(1, color="#444", lw=1.3)
ax.set_ylim(0, 4.35)
ax.set_xlim(-0.6, 5.6)
ax.set_xticks(x, labels)
ax.set_ylabel("Odds ratio (95% CI)")
ax.grid(axis="y", color="#ddd", ls=(0, (3, 4)))
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.set_title(
    "Pleiotropic emVar-mapped genes vs. disease DEGs",
    fontsize=18,
    weight="bold",
    pad=20,
)
fig.subplots_adjust(left=0.08, right=0.985, bottom=0.27, top=0.86)
fig.text(
    0.02,
    0.035,
    "Conditional Fisher OR with two-sided exact 95% CI; p: one-sided Fisher enrichment test.\nq: BH-adjusted across the original 30 tests (6 disease sets x 5 gene sets); no re-adjustment after filtering.\nAll signs pooled; source FDR < 0.05, no effect-size cutoff. Rexach: INS, pooled LME proxy background.\nSCZ: PFC. Bipolar/MDD: sACC bulk; Bipolar uses inferred input background.",
    fontsize=9,
    linespacing=1.45,
)
for ext in ["pdf", "png"]:
    fig.savefig(OUT / f"{STEM}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
(BASE / f"{STEM}_validation.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "plotted_rows": 6,
            "target": "Pleiotropic",
            "p_recomputed_verified": True,
            "BH_30_recomputed_verified": True,
            "display_precision": "4 significant digits; full precision in TSV",
            "source": "fisher_results.tsv",
        },
        indent=2,
    )
    + "\n"
)
print(s[["study", "disease", "p_annotation", "q_annotation"]].to_string(index=False))
