from pathlib import Path
import json
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

T = TABLE_OUT
order = [("Rexach2024", "AD"), ("Rexach2024", "bvFTD"), ("Rexach2024", "PSP")]
labels = ["AD", "bvFTD", "PSP"]
categories = ["Pleiotropic", "Alcohol-specific"]
sets = labels + categories
mp = pd.read_csv(INPUT / "MPRA_target_gene_sets.tsv", sep="\t")
gs = pd.read_csv(INPUT / "disease_gene_sets.tsv.gz", sep="\t")
mapped = set(mp.loc[mp.set_name.eq("All emVar-mapped"), "gene"])
refs = {
    label: set(
        gs.loc[
            gs.study.eq(study)
            & gs.disease.eq(disease)
            & gs.context.eq("All")
            & gs.kind.eq("pos"),
            "gene",
        ]
    )
    for (study, disease), label in zip(order, labels)
}
universe = mapped & set.union(*refs.values())
members = pd.DataFrame({"gene": sorted(universe)})
for label in labels:
    members[label] = members.gene.isin(refs[label])
for label in categories:
    members[label] = members.gene.isin(set(mp.loc[mp.set_name.eq(label), "gene"]))
counts = (
    members.groupby(sets, sort=False)
    .agg(count=("gene", "size"), genes=("gene", lambda x: ";".join(sorted(x))))
    .reset_index()
    .sort_values("count", ascending=False, kind="stable")
    .reset_index(drop=True)
)
assert counts["count"].sum() == len(members)
for label in sets:
    assert counts.loc[counts[label], "count"].sum() == members[label].sum()
stem = "UpSet_all_emvar_mapped_with_categories"
members.to_csv(T / f"{stem}_membership.tsv", sep="\t", index=False)
counts.to_csv(T / f"{stem}_counts.tsv", sep="\t", index=False)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "pdf.fonttype": 42})
n = len(counts)
k = len(sets)
width = max(16, 6 + 0.35 * n)
fig = plt.figure(figsize=(width, 10))
grid = fig.add_gridspec(
    2,
    2,
    width_ratios=[3.5, max(6, 0.35 * n)],
    height_ratios=[3.1, 3.6],
    left=0.14,
    right=0.99,
    top=0.80,
    bottom=0.16,
    hspace=0.04,
    wspace=0.04,
)
bar = fig.add_subplot(grid[0, 1])
mat = fig.add_subplot(grid[1, 1], sharex=bar)
sizes = fig.add_subplot(grid[1, 0], sharey=mat)
x = np.arange(n)
bar.bar(x, counts["count"], width=0.65, color="#4c849f")
for i, c in enumerate(counts["count"]):
    bar.text(i, c, str(c), ha="center", va="bottom", fontsize=10)
bar.set_ylim(0, counts["count"].max() * 1.25)
bar.set_ylabel("Exclusive intersection size")
bar.tick_params(axis="x", bottom=False, labelbottom=False)
for i in range(k):
    mat.axhspan(i - 0.5, i + 0.5, color="#f2f2f2" if i % 2 == 0 else "white", zorder=0)
for i, row in counts.iterrows():
    active = np.flatnonzero(row[sets].to_numpy(dtype=bool))
    mat.scatter([i] * k, range(k), s=25, color="#d9d9d9")
    mat.plot([i] * len(active), active, color="#303030", lw=1.2)
    mat.scatter([i] * len(active), active, s=30, color="#303030", zorder=4)
mat.set_ylim(k - 0.5, -0.5)
mat.set_xlim(-0.6, n - 0.4)
mat.set_xticks([])
mat.tick_params(axis="y", left=False, labelleft=False)
totals = members[sets].sum()
sizes.barh(
    range(k),
    totals,
    height=0.55,
    color=["#4c849f"] * len(labels) + ["#ab83b5", "#c78645"],
)
sizes.set_yticks(range(k), sets)
sizes.tick_params(axis="y", length=0)
sizes.set_xlim(max(totals) * 1.35, 0)
sizes.set_xlabel("Gene set size")
for i, c in enumerate(totals):
    sizes.text(c + max(totals) * 0.03, i, str(c), ha="right", va="center", fontsize=11)
bar.spines[["top", "right", "bottom"]].set_visible(False)
for ax in [mat, sizes]:
    ax.spines[["top", "right", "bottom", "left"]].set_visible(False)
fig.suptitle(
    "Disease DEGs: intersections within all emVar-mapped genes",
    fontsize=22,
    weight="bold",
    y=0.97,
)
fig.text(
    0.5,
    0.90,
    f"{len(mapped):,} mapped genes | {len(members):,} in ≥1 disease DEG set | {len(mapped)-len(members):,} in none\nIncluding Pleiotropic / Alcohol-specific membership",
    ha="center",
    fontsize=14,
)
fig.text(
    0.02,
    0.035,
    "All non-empty intersections. Only mapped genes in ≥1 disease DEG set are shown; bars are mutually exclusive combinations.\nSet sizes use the same filtered genes. Rexach2024: INS only, AD / bvFTD / PSP. All signs pooled.\nDEG: source FDR < 0.05, no effect-size cutoff. Disease rows union the included cell contexts.",
    fontsize=11,
)
for ext in ["png", "pdf"]:
    fig.savefig(OUT / f"{stem}.{ext}", dpi=180, bbox_inches="tight", facecolor="white")
plt.close(fig)
