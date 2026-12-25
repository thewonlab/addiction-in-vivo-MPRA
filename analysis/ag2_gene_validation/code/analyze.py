from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
from scipy.stats import fisher_exact
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.backends.backend_pdf import PdfPages

O = Path(__file__).resolve().parents[1]
T = O / "tables"
F = O / "figures"
a = pd.read_csv(O / "inputs/variant_annotations.tsv", sep="\t")
a = a[a.EmVar.isin(["Enhancing emVar", "Silencing emVar", "Other emVar"])]
e = pd.read_csv(O / "inputs/final_figure_gene_mapping_evidence.tsv", sep="\t")
e = e[e.eid.isin(a.eid)]
conditions = pd.read_csv(O / "inputs/conditions.tsv", sep="\t")
co = [
    ("Enhancing", set(a.loc[a.EmVar.eq("Enhancing emVar"), "eid"])),
    ("Silencing", set(a.loc[a.EmVar.eq("Silencing emVar"), "eid"])),
] + [
    (name, set(a.loc[a.locus_label.eq(label), "eid"]))
    for name, label in [
        ("Pleiotropic", "pleiotropic"),
        ("Alcohol-specific", "alcohol-specific"),
        ("Smoking-specific", "smoking-specific"),
    ]
]
colors = ["#c776a5", "#56aaa4", "#8d70b2", "#6e99c6", "#d5a04a"]
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)
recs = []
vens = []
freqs = []
five = []
tracks = []
pairs = []
member = []
audit = []
prepared = []
comparisons = []
comparison_summary = []


def bh(p):
    p = np.asarray(p)
    ix = np.argsort(p)
    q = np.empty(len(p))
    q[ix] = np.minimum(
        1,
        np.minimum.accumulate((p[ix] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1],
    )
    return q


for c in conditions.itertuples():
    key = c.condition.replace(":", "_")
    raw = pd.read_parquet(T / (key + "_all_genes.parquet"))
    assert raw.eid.nunique() == len(a)
    tracks.extend(
        raw[["condition", "track_name", "imputation_mode", "Assay title", "endedness"]]
        .drop_duplicates()
        .to_dict("records")
    )
    # Symbols match the original reference mapping. Collapse duplicate symbols deterministically, retain source gene IDs in full table.
    x = (
        raw[raw.gene_type.eq("protein_coding")]
        .sort_values(
            ["eid", "target", "abs_raw", "gene_id"], ascending=[True, True, False, True]
        )
        .drop_duplicates(["eid", "target"])
        .copy()
    )
    x = x.merge(a[["eid", "LOC"]], on="eid", validate="many_to_one")
    x["existing_link"] = pd.MultiIndex.from_frame(x[["eid", "target"]]).isin(
        pd.MultiIndex.from_frame(e[["eid", "gene"]].drop_duplicates())
    )
    z = (
        x[x.abs_raw.gt(0)]
        .sort_values(
            ["eid", "abs_raw", "target", "gene_id"], ascending=[True, False, True, True]
        )
        .copy()
    )
    z["rank"] = z.groupby("eid").cumcount() + 1
    sel = z[z["rank"] <= 3].copy()
    assert sel.groupby("eid").size().max() <= 3
    sel.to_csv(T / (key + "_Top3_candidates.tsv"), sep="\t", index=False)
    x.to_parquet(T / (key + "_protein_coding_candidates.parquet"), index=False)
    cover = (
        e[["eid", "gene"]]
        .drop_duplicates()
        .merge(
            x[["eid", "target", "abs_raw"]],
            left_on=["eid", "gene"],
            right_on=["eid", "target"],
            how="left",
            validate="one_to_one",
        )
    )
    cover["scored"] = cover.target.notna()
    cover["condition"] = c.condition
    cover.to_csv(T / (key + "_reference_pair_coverage.tsv"), sep="\t", index=False)
    calibrated = pd.read_parquet(
        O
        / "nonemvar_calibration/tables"
        / (key + "_emvar_calibrated_candidates.parquet")
    )[["eid", "target", "nonemvar_percentile"]]
    x = x.merge(calibrated, on=["eid", "target"], validate="one_to_one")
    assert x.nonemvar_percentile.notna().all()
    parts = []
    for label, ev in [
        ("Overall union", e),
        ("eQTL", e[e.mapping_source.ne("ABC")]),
        ("ABC", e[e.mapping_source.eq("ABC")]),
    ]:
        ee = (
            ev[["eid", "gene"]]
            .drop_duplicates()
            .merge(
                x[["eid", "target", "raw_score", "abs_raw", "nonemvar_percentile"]],
                left_on=["eid", "gene"],
                right_on=["eid", "target"],
                how="inner",
                validate="one_to_one",
            )
        )
        ee["mapping_group"] = label
        ee["condition"] = c.condition
        parts.append(ee)
        vals = ee.abs_raw.to_numpy()
        q = np.quantile(vals, [0, 0.25, 0.5, 0.75, 1])
        five.append(
            dict(
                condition=c.condition,
                group=label,
                n=len(vals),
                min=q[0],
                q25=q[1],
                median=q[2],
                q75=q[3],
                max=q[4],
                zero=int((vals == 0).sum()),
            )
        )
    pp = pd.concat(parts, ignore_index=True)
    pairs.append(pp)
    cc = []
    vv = []
    ff = []
    for name, ids in co:
        xx = x[x.eid.isin(ids)]
        ss = sel[sel.eid.isin(ids)]
        existing = xx[xx.existing_link]
        den = existing.eid.nunique()
        hit = ss[ss.existing_link].eid.nunique()
        r = dict(
            condition=c.condition,
            tissue=c.biosample_name,
            cohort=name,
            n_input=len(ids),
            denominator=den,
            recovered=hit,
            recovery=hit / den if den else np.nan,
            unscored_existing_pairs=int(((cover.eid.isin(ids)) & ~cover.scored).sum()),
            n_selected_pairs=len(ss),
        )
        cc.append(r)
        recs.append(r)
        old = set(existing.target)
        ag = set(ss.target)
        univ = set(xx.target)
        both = old & ag
        onlyold = old - ag
        onlyag = ag - old
        neither = univ - (old | ag)
        odds, pv = fisher_exact(
            [[len(both), len(onlyold)], [len(onlyag), len(neither)]],
            alternative="greater",
        )
        vr = dict(
            condition=c.condition,
            cohort=name,
            existing_only=len(onlyold),
            shared=len(both),
            AG2_only=len(onlyag),
            neither=len(neither),
            universe=len(univ),
            odds_ratio=odds,
            p=pv,
        )
        vv.append(vr)
        for cat, genes in [
            ("existing_only", onlyold),
            ("shared", both),
            ("AG2_only", onlyag),
        ]:
            member.extend(
                dict(condition=c.condition, cohort=name, category=cat, gene=g)
                for g in sorted(genes)
            )
        f = (
            ss.groupby("target")
            .agg(n_variants=("eid", "nunique"), n_loci=("LOC", "nunique"))
            .reset_index()
            .sort_values(["n_variants", "target"], ascending=[False, True])
        )
        f["condition"] = c.condition
        f["cohort"] = name
        ff.append(f)
        freqs.append(f)
    for r, q in zip(vv, bh([r["p"] for r in vv])):
        r["q_within_condition"] = q
    vens += vv
    prepared.append((c, raw, x, sel, pp, cc, vv, ff))
    audit.append(
        dict(
            condition=c.condition,
            n_emvars=len(a),
            n_protein_coding_pairs=len(x),
            n_nonzero_pairs=len(z),
            n_selected_pairs=len(sel),
            n_variants_with_candidates=x.eid.nunique(),
            n_variants_with_nonzero=z.eid.nunique(),
            track_modes=raw.imputation_mode.unique().tolist(),
        )
    )
for r, q in zip(vens, bh([r["p"] for r in vens])):
    r["q_across_30_tests"] = q
with PdfPages(F / "AG2_RNA_mapping_validation_six_conditions.pdf") as bundle:
    for c, raw, x, sel, pp, cc, vv, ff in prepared:
        key = c.condition.replace(":", "_")
        fig = plt.figure(figsize=(20, 17))
        gs = fig.add_gridspec(
            3, 10, height_ratios=[1.1, 0.85, 1.15], hspace=0.65, wspace=1.4
        )
        ax = fig.add_subplot(gs[0, :5])
        bx = fig.add_subplot(gs[0, 5:])
        modes = ", ".join(raw.imputation_mode.unique())
        ax.bar(range(5), [r["recovery"] * 100 for r in cc], color=colors)
        for i, r in enumerate(cc):
            ax.text(
                i,
                r["recovery"] * 100 + 2,
                f"{r['recovery']:.1%}\n({r['recovered']}/{r['denominator']})",
                ha="center",
                fontsize=10,
            )
        ax.set(
            ylim=(0, 110),
            ylabel="Variants with a recovered link (%)",
            title="A  Existing mapping recovery | |RNA effect| Top3",
        )
        ax.set_xticks(range(5), [n for n, _ in co], rotation=25, ha="right")
        ax.spines[["top", "right"]].set_visible(False)
        labels = ["Overall union", "eQTL", "ABC"]
        ticklabels = []
        for i, label in enumerate(labels):
            mapped = pp[pp.mapping_group.eq(label)][
                ["eid", "target", "raw_score", "abs_raw", "nonemvar_percentile"]
            ].copy()
            eligible = set(mapped.eid)
            unmapped = x[x.eid.isin(eligible) & ~x.existing_link][
                ["eid", "target", "raw_score", "abs_raw", "nonemvar_percentile"]
            ].copy()
            assert (
                not pd.MultiIndex.from_frame(unmapped[["eid", "target"]])
                .isin(pd.MultiIndex.from_frame(e[["eid", "gene"]]))
                .any()
            )
            for offset, (status, df, col) in zip(
                [-0.19, 0.19],
                [("Mapped", mapped, "#c776a5"), ("Not mapped", unmapped, "#9aadb9")],
            ):
                df["condition"] = c.condition
                df["mapping_group"] = label
                df["mapping_status"] = status
                comparisons.append(df)
                vals = df.nonemvar_percentile.to_numpy()
                pos = i + offset
                box = bx.boxplot(
                    [vals],
                    positions=[pos],
                    widths=0.32,
                    patch_artist=True,
                    showfliers=False,
                    whis=1.5,
                    manage_ticks=False,
                    medianprops={"color": "#333", "linewidth": 1.5},
                )
                box["boxes"][0].set_facecolor(col)
                box["boxes"][0].set_alpha(0.8)
                vq = np.quantile(vals, [0, 0.25, 0.5, 0.75, 1])
                comparison_summary.append(
                    dict(
                        condition=c.condition,
                        mapping_group=label,
                        status=status,
                        n_pairs=len(df),
                        n_variants=df.eid.nunique(),
                        min=vq[0],
                        q25=vq[1],
                        median=vq[2],
                        q75=vq[3],
                        max=vq[4],
                        n_zero=int((vals == 0).sum()),
                    )
                )
            ticklabels.append(f"{label}\n{len(mapped):,} / {len(unmapped):,} pairs")
        from matplotlib.patches import Patch

        bx.legend(
            handles=[
                Patch(color="#c776a5", label="Mapped"),
                Patch(color="#9aadb9", label="Not mapped"),
            ],
            loc="upper center",
            ncol=2,
            frameon=False,
            fontsize=9,
        )
        bx.set_xticks(range(3), ticklabels)
        bx.set_ylim(-0.03, 1.18)
        bx.set_yticks([0, 0.25, 0.5, 0.75, 1])
        bx.set_ylabel("Non-emVar-referenced |RNA effect| percentile")
        bx.set_title("B  Mapped vs not mapped | same variants, all candidate scores")
        bx.spines[["top", "right"]].set_visible(False)
        for j, ((name, ids), v, f) in enumerate(zip(co, vv, ff)):
            vx = fig.add_subplot(gs[1, j * 2 : j * 2 + 2])
            vx.add_patch(Circle((-0.4, 0), 0.85, color="#64a6b5", alpha=0.6))
            vx.add_patch(Circle((0.4, 0), 0.85, color="#cc82ab", alpha=0.6))
            for xpos, k in [(-0.8, "existing_only"), (0, "shared"), (0.8, "AG2_only")]:
                vx.text(
                    xpos,
                    0,
                    str(v[k]),
                    ha="center",
                    va="center",
                    fontsize=17,
                    fontweight="bold" if xpos == 0 else "normal",
                )
            vx.text(-0.65, -1, "Existing", ha="center")
            vx.text(0.65, -1, "AG2 Top3", ha="center")
            vx.text(
                0,
                -1.3,
                f"OR={v['odds_ratio']:.2f}\np={v['p']:.2g}; q={v['q_within_condition']:.2g}",
                ha="center",
                fontsize=9,
            )
            vx.set_title(("C  " if j == 0 else "") + name + f"\n{len(ids):,} emVars")
            vx.set_xlim(-1.5, 1.5)
            vx.set_ylim(-1.7, 1.1)
            vx.set_aspect("equal")
            vx.axis("off")
            fx = fig.add_subplot(gs[2, j * 2 : j * 2 + 2])
            top = f.head(10).iloc[::-1]
            fx.barh(top.target, top.n_variants, color=colors[j])
            maxn = top.n_variants.max() if len(top) else 1
            for i, r in enumerate(top.itertuples()):
                fx.text(
                    r.n_variants + maxn * 0.03,
                    i,
                    f"{r.n_variants} ({r.n_loci})",
                    va="center",
                    fontsize=9,
                )
            fx.set_xlim(0, maxn * 1.5)
            fx.set_xlabel("Unique emVars (distinct loci)")
            fx.set_title(("D  " if j == 0 else "") + name)
            fx.spines[["top", "right"]].set_visible(False)
            fx.tick_params(axis="y", labelsize=9)
        fig.suptitle(
            f"AlphaGenome 2 | {c.biosample_name} ({c.condition})\nTotal RNA-seq, paired-ended | {modes} | Top3 protein-coding targets",
            fontsize=19,
            y=0.985,
        )
        fig.text(
            0.5,
            0.025,
            "A: denominator includes variants with a scored existing protein-coding link (including zero effects); recovered means ≥1 exact variant–gene link selected.\nB: Non-emVar-referenced percentiles; boxes = median/IQR, whiskers = 1.5 IQR; outliers hidden, all scored pairs included. C: unique-gene overlap, not necessarily the same variant; circles not proportional.\nC: one-sided Fisher; q = BH across five cohorts within this condition; global 30-test q also saved. Background: all scored protein-coding genes in that cohort.\nD: nonzero absolute effect Top3; ties broken by gene symbol/ID. Counts are descriptive; nearby variants and overlapping cohorts are not independent. Cannabis-specific excluded.",
            ha="center",
            fontsize=10,
        )
        fig.subplots_adjust(left=0.07, right=0.98, top=0.90, bottom=0.12)
        bundle.savefig(fig)
        fig.savefig(F / f"AG2_RNA_existing_mapping_validation_{key}_total_top3.pdf")
        fig.savefig(
            F / f"AG2_RNA_existing_mapping_validation_{key}_total_top3.png", dpi=150
        )
        plt.close(fig)
for name, data in [
    ("recovery_by_annotation", recs),
    ("gene_overlap_fisher", vens),
    ("existing_mapping_raw_score_five_number_summary", five),
    ("included_tracks", tracks),
    ("gene_overlap_membership", member),
]:
    pd.DataFrame(data).to_csv(T / (name + ".tsv"), sep="\t", index=False)
pd.concat(comparisons).to_csv(
    T / "mapped_vs_unmapped_percentile_scores.tsv.gz", sep="\t", index=False
)
pd.DataFrame(comparison_summary).to_csv(
    T / "mapped_vs_unmapped_percentile_summary.tsv", sep="\t", index=False
)
pd.concat(freqs).to_csv(T / "target_gene_frequencies.tsv", sep="\t", index=False)
pd.concat(pairs).to_csv(
    T / "existing_mapping_scored_pairs.tsv.gz", sep="\t", index=False
)
(O / "validation.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "conditions": audit,
            "source_table_sha256": {
                str(p.relative_to(O)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (O / "inputs").glob("*.tsv")
            },
            "selection": "nonzero abs raw Top3 only",
            "calibrated_quantile_used": False,
            "panel_B": "Non-emVar empirical percentile boxplots",
        },
        indent=2,
    )
)
print(
    pd.DataFrame(recs)[
        ["tissue", "cohort", "recovered", "denominator", "recovery"]
    ].to_string(index=False)
)
print("ANALYSIS COMPLETE", flush=True)
