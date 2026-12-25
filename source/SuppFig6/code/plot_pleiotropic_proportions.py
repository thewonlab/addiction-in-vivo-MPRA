from pathlib import Path
import json, os
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

R = Path(__file__).resolve().parents[1]
T = R / "tables/pleiotropic_proportions"
I = T / "inputs"
O = Path(os.environ.get("PROPORTION_OUTPUT_DIR", str(R / "plots/regenerated")))
O.mkdir(parents=True, exist_ok=True)
v = pd.read_csv(I / "variant_labels.tsv", sep="\t")
l = pd.read_csv(I / "locus_labels.tsv", sep="\t")
m = pd.read_csv(I / "gene_mapping.tsv", sep="\t")
v = v[v.is_functional_emvar.eq(True)].copy()
assert v.eid.is_unique
assert not v.duplicated(["chr", "pos", "A1_allele", "A2_allele"]).any()
v = v.merge(l[["LOC", "locus_label"]], on="LOC", how="left", validate="many_to_one")
assert v.locus_label.notna().all()
v["pleiotropic_locus_emvar"] = v.locus_label.eq("pleiotropic")
assert set(m.variant) <= set(v.eid)
m = m.merge(
    v[["eid", "pleiotropic_locus_emvar"]],
    left_on="variant",
    right_on="eid",
    validate="many_to_one",
)
assert (m.Pleiotropic.eq("pleiotropic") == m.pleiotropic_locus_emvar).all()
g = m.groupby("gene").agg(
    pleiotropic_emvar_mapped=("pleiotropic_locus_emvar", "any"),
    n_mapped_emvars=("variant", "nunique"),
)
g["n_pleiotropic_emvars"] = (
    m[m.pleiotropic_locus_emvar]
    .groupby("gene")
    .variant.nunique()
    .reindex(g.index, fill_value=0)
)
assert len(g) == 659 and g.pleiotropic_emvar_mapped.sum() == 188
v.to_csv(T / "emvar_pleiotropic_locus_membership.tsv", sep="\t", index=False)
g.to_csv(T / "emvar_mapped_gene_pleiotropic_membership.tsv", sep="\t")
m.to_csv(T / "emvar_gene_mapping_evidence.tsv", sep="\t", index=False)
rows = []
for name, n, k in [
    ("emVar", len(v), int(v.pleiotropic_locus_emvar.sum())),
    ("emVar-mapped gene", len(g), int(g.pleiotropic_emvar_mapped.sum())),
]:
    for label, count in [("Pleiotropic", k), ("Remaining", n - k)]:
        rows.append(
            dict(
                entity=name,
                category=label,
                n=count,
                total=n,
                proportion=count / n,
                percent=100 * count / n,
            )
        )
s = pd.DataFrame(rows)
s.to_csv(T / "pleiotropic_proportion_counts.tsv", sep="\t", index=False)
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "DejaVu Sans",
        "font.size": 11,
    }
)
colors = ["#B85C80", "#D9DEE4"]


def panel(ax, entity, title):
    d = s[s.entity.eq(entity)]
    bottom = 0
    for i, rec in enumerate(d.itertuples()):
        ax.bar(
            0,
            rec.proportion,
            bottom=bottom,
            width=0.52,
            color=colors[i],
            edgecolor="white",
            linewidth=1,
        )
        ax.text(
            0,
            bottom + rec.proportion / 2,
            f"{rec.percent:.1f}%\n(n = {rec.n:,})",
            ha="center",
            va="center",
            color="white" if i == 0 else "#303842",
            fontsize=12,
            weight="bold" if i == 0 else "normal",
        )
        bottom += rec.proportion
    ax.set_ylim(0, 1)
    ax.set_xlim(-0.65, 0.65)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_ylabel("Proportion")
    ax.set_xticks([0], [f"{entity}s\nN = {int(d.total.iloc[0]):,}"])
    ax.set_title(title, pad=16, fontsize=12)
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.tick_params(axis="x", length=0)


settings = [
    ("emVar", "emvar_pleiotropic_proportion", "emVars in pleiotropic loci"),
    (
        "emVar-mapped gene",
        "mapped_gene_pleiotropic_proportion",
        "Genes mapped to pleiotropic-locus emVars",
    ),
]
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.7))
for ax, (entity, stem, title) in zip(axes, settings):
    panel(ax, entity, title)
fig.subplots_adjust(left=0.09, right=0.98, bottom=0.23, top=0.86, wspace=0.48)
fig.legend(
    [plt.Rectangle((0, 0), 1, 1, color=c) for c in colors],
    ["Pleiotropic-locus associated", "Remaining"],
    loc="lower center",
    ncol=2,
    frameon=False,
    bbox_to_anchor=(0.5, 0.02),
)
for ext in ["png", "pdf"]:
    fig.savefig(
        O / ("pleiotropic_proportions_combined." + ext), dpi=300, facecolor="white"
    )
plt.close(fig)
(T / "METHODS.txt").write_text(
    "1000G EUR / Option 2 / locus-level classification. A pleiotropic locus contains at least one qualifying functional emVar supported by LAVA and PLEIO. All functional emVars in such loci count in the numerator, regardless of their own variant-level label. The emVar denominator uses the existing is_functional_emvar flag (1510 distinct variants, including 3 labeled Other emVar); no atlas expression filter. Remaining includes substance-specific and nodecision loci, so it is not labeled substance-specific. Genes use the union of the existing ABC, MetaBrain and meta-sc eQTL mapping table, inheriting its mapping/orphan exclusions. Count each symbol once; any link to a pleiotropic-locus emVar qualifies, even if other links are specific or undecided. No new mapping threshold, expression filtering, PPI expansion or statistical test. Reproduce: python scripts/plot_pleiotropic_proportions.py; all data inputs are local.\n"
)
print(s.to_string(index=False))
