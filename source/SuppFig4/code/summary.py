from pathlib import Path
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform
import numpy as np
import pandas as pd

plt.rcParams.update({"pdf.fonttype": 42, "font.size": 8})


def save(fig, dest, name):
    fig.tight_layout()
    fig.savefig(Path(dest) / "plots" / (name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


for tag, n in [("Individual", 28), ("Pooled", 14)]:
    df = pd.read_csv("SuppFig1/tables/" + tag + "_reproducibility.tsv.gz", sep="\t")
    assert len(df) == n * (n - 1) // 2
    ids = sorted(set(df.sample_1) | set(df.sample_2))
    m = pd.DataFrame(np.eye(n), index=ids, columns=ids)
    for row in df.itertuples():
        m.at[row.sample_1, row.sample_2] = m.at[row.sample_2, row.sample_1] = (
            row.pearson_r
        )
    ix = leaves_list(linkage(squareform(1 - m.values), method="average"))
    m = m.iloc[ix, ix]
    fig, ax = plt.subplots(figsize=(6, 5))
    img = ax.imshow(m, cmap="RdBu_r")
    ax.set_xticks(range(n), m.index, rotation=90)
    ax.set_yticks(range(n), m.index)
    fig.colorbar(img, ax=ax, label="Pearson r")
    ax.set_title(tag + " log₂(RNA/DNA) reproducibility")
    save(fig, "SuppFig1", tag)
folder = Path("SuppFig4/tables")


def load(p):
    return pd.read_csv(next(folder.glob(p)))


counts = load("*stage_only*csv")
bycell = load("*stacked*csv")
forest = load("*fisher*csv")


def stack(data, key, name):
    x = data.pivot(index="EmVar", columns=key, values="frac")
    fig, ax = plt.subplots(figsize=(6, 2.4))
    x.plot.barh(stacked=True, ax=ax, cmap="Set2", width=0.7)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.18),
        ncol=5,
        fontsize=7,
        frameon=False,
    )
    ax.set(xlim=(0, 1), ylabel="")
    for c in ax.containers:
        ax.bar_label(
            c,
            labels=[f"{v:.0%}" for v in c.datavalues],
            label_type="center",
            fontsize=7,
        )
    save(fig, "SuppFig4", name)


stack(counts, "within_celltype_stage", "development")
stack(bycell, "celltype_focused_celltype", "celltype")
fig, ax = plt.subplots(figsize=(5, 2.8))
ax.axvline(0, color="gray", ls=":")
ax.errorbar(
    forest.log_or,
    forest.celltype,
    xerr=forest.log_or_se,
    fmt="o",
    capsize=3,
    color="#55799d",
)
ax.set_xlabel("log OR (enhancing / silencing) ± SE")
save(fig, "SuppFig4", "odds")
d = load("*variant*csv").dropna(subset=["EmVar"])
v = pd.read_csv("Fig2/tables/Fig2c_chr_acc_dev_stage_celltype_scaled_signal.csv")
d = d.merge(
    v.drop(columns=["EmVar", "alcohol", "smoking", "cannabis"]),
    on="id",
    validate="one_to_one",
)
assert len(d) == 1518
cells = ["Exc", "Inh", "Astro", "Oligo"]
fig, axes = plt.subplots(1, 2, figsize=(6, 6))
for ax, label in zip(axes, ["Silencing emVar", "Enhancing emVar"]):
    a = d[d.EmVar == label].copy()
    a["key"] = a.focused_celltype.map(dict(zip(cells + ["Broad"], range(5))))
    a = a.sort_values(["key", "celltype_assignment_score"], ascending=[True, False])
    m = np.column_stack(
        [a.filter(regex="^" + c + "_.*atac_avg$").mean(axis=1) for c in cells]
    )
    z = (m - m.mean(1, keepdims=True)) / m.std(1, ddof=1, keepdims=True)
    im = ax.imshow(
        z, aspect="auto", cmap="RdYlBu_r", vmin=-1, vmax=1, interpolation="nearest"
    )
    ax.set_xticks(range(4), cells)
    ax.set_title(f"{label} (n={len(a)})")
    for y in np.flatnonzero(a.key.diff().fillna(0)):
        ax.axhline(y - 0.5, color="black", lw=0.7)
save(fig, "SuppFig4", "accessibility")
d = pd.read_csv("SuppFig5/tables/fig3_all_mapped_genes_locus_plot_source.tsv", sep="\t")
u = pd.read_csv("SuppFig5/tables/fig3_kd_locus_plot_universe.tsv", sep="\t")
fig, axes = plt.subplots(3, 1, figsize=(14, 5), sharex=True)
for ax, (sub, x) in zip(axes, d.groupby("substance")):
    for k, rows in x.groupby("mapping_class"):
        ax.scatter(
            rows.locus_rank,
            rows.mapping_class,
            s=rows.n_mapped_genes * 10,
            alpha=0.7,
            label=k,
        )
    ax.set_title(sub, loc="left")
    ax.set_xlim(0, u.locus_rank.max() + 1)
ax.set_xlabel("Locus rank")
save(fig, "SuppFig5", "gene_counts_by_locus")
