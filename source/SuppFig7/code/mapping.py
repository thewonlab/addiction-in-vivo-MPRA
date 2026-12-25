"""Recover linked genes among testable variants and audit enrichment."""

import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.stats import fisher_exact
import numpy as np

base = Path(__file__).resolve().parents[1]


def read(n):
    return pd.read_csv(base / "tables" / (n + ".tsv.gz"), sep="\t", low_memory=False)


t = read("TF_permutation_tests").query('rule=="top3"').set_index("cohort")
r = read("RNA_mapping_tests").query('condition=="UBERON:0001870"').set_index("cohort")
a = read("AG2_variant_annotations")[["eid", "EmVar"]]
g = (
    read("AG2_RNA_top3")
    .query('condition=="UBERON:0001870"')
    .merge(a, on="eid", validate="many_to_one")
)
eligible = (
    pd.read_csv(base / "tables/UBERON_0001870_reference_pair_coverage.tsv", sep="\t")
    .query("scored")
    .eid.unique()
)
g = g[g.eid.isin(eligible)]
fig, axes = plt.subplots(1, 4, figsize=(12, 3.3))
for i, (c, col) in enumerate(zip(["Silencing", "Enhancing"], ["#65c1bf", "#a0539f"])):
    x = t.loc[c]
    assert np.isclose((1 + x.n_at_least_observed) / (1 + x.n_randomizations), x.p_mc)
    for j, (z, lo, hi) in enumerate(
        [
            (x.null_mean, x.null_low, x.null_high),
            (x.observed_rate, x.observed_ci_low, x.observed_ci_high),
        ]
    ):
        axes[0].bar(
            i + (j - 0.5) * 0.37,
            z * 100,
            width=0.35,
            color=col if j else "#bbb",
            yerr=[[100 * (z - lo)], [100 * (hi - z)]],
            capsize=3,
        )
    axes[0].text(i, 16, f"P = {x.p_mc:.2g}", ha="center")
    u = g[g.EmVar == c + " emVar"].groupby("eid").existing_link.max()
    print(c, len(u), u.sum())
    assert (len(u), u.sum()) == [(518, 307), (532, 355)][i]
    y = r.loc[c]
    p = fisher_exact(
        [[y.shared, y.existing_only], [y.AG2_only, y.neither]], alternative="greater"
    )[1]
    assert np.isclose(p, y.p, rtol=1e-7, atol=0)
    axes[1].bar(i, 100 * u.mean(), width=0.6, color=col)
    axes[1].text(
        i, 100 * u.mean() + 2, f"{u.mean():.1%}\n({u.sum()}/{len(u)})", ha="center"
    )
    ax = axes[i + 2]
    ax.set(xlim=(-1.6, 1.6), ylim=(-1.6, 1.6), aspect="equal", title=c)
    ax.axis("off")
    for j, color in enumerate([col, "#ccc"]):
        ax.add_patch(Circle((j - 0.5, 0), 0.98, color=color, alpha=0.7))
    for j, n in enumerate([y.existing_only, y.shared, y.AG2_only]):
        ax.text(j - 1, 0, str(int(n)), ha="center")
    ax.text(0, -1.36, f"OR = {y.odds_ratio:.2f}\nP = {p:.3g}", ha="center")
for ax, lab, m in zip(axes[:2], ["TF", "gene"], [21, 100]):
    ax.set(
        xticks=[0, 1],
        xticklabels=["Silencing", "Enhancing"],
        ylim=(0, m),
        ylabel=f"Variants with a recovered {lab} (%)",
    )
fig.tight_layout()
fig.savefig(base / "plots/mapping.pdf")
