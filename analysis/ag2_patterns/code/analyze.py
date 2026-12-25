from pathlib import Path
import pandas as pd, numpy as np, json, textwrap
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

O = Path(__file__).resolve().parents[1]
T = O / "tables"
F = O / "figures"
a = pd.read_csv(O / "inputs/analyzed_variants.tsv", sep="\t").set_index("eid")
cs = pd.read_csv(O / "inputs/conditions.tsv", sep="\t")
groups = {"enh": "Enhancing emVar", "non": "Non-emVar", "sil": "Silencing emVar"}
pairs = ["enh_non", "non_sil", "enh_sil"]
rows = []
matrices = {}
catalogs = []
skips = []
for c in cs.itertuples():
    k = c.condition.replace(":", "_")
    x = pd.read_parquet(T / (k + "_scores.parquet"))
    assert x.index.is_unique and set(x.index) == set(a.index)
    x = x.reindex(a.index)
    cat = pd.read_csv(T / (k + "_catalog.tsv"), sep="\t").fillna("")
    assert x.index.equals(a.index)
    matrices[c.condition] = x
    catalogs.append(cat)
    for r in cat.to_dict("records"):
        vals = {
            g: x.loc[a.EmVar.eq(label), r["feature"]].dropna().to_numpy(float)
            for g, label in groups.items()
        }
        for g, v in vals.items():
            r["n_" + g] = len(v)
            r["median_" + g] = np.median(v) if len(v) else np.nan
            r["mean_" + g] = np.mean(v) if len(v) else np.nan
        if min(map(len, vals.values())) < 50:
            skips.append(dict(r, reason="fewer_than_50_in_a_group"))
            continue
        if len(np.unique(np.concatenate(list(vals.values())))) < 2:
            skips.append(dict(r, reason="constant"))
            continue
        for ga, gb in [("enh", "non"), ("non", "sil"), ("enh", "sil")]:
            u, p = mannwhitneyu(
                vals[ga],
                vals[gb],
                alternative="two-sided",
                method="asymptotic",
                use_continuity=True,
            )
            r["p_" + ga + "_" + gb] = p
            r["auc_" + ga + "_" + gb] = u / (len(vals[ga]) * len(vals[gb]))
        rows.append(r)
    print("TESTED", c.condition, len(cat), flush=True)
d = pd.DataFrame(rows)
ps = d[["p_" + p for p in pairs]].to_numpy()
qs = multipletests(ps.ravel(), method="fdr_bh")[1].reshape(ps.shape)
for i, p in enumerate(pairs):
    d["q_" + p] = qs[:, i]
d.to_csv(T / "all_features_wilcoxon.tsv", sep="\t", index=False)
pd.concat(catalogs).to_csv(T / "feature_catalog.tsv", sep="\t", index=False)
pd.DataFrame(skips).to_csv(T / "excluded_features.tsv", sep="\t", index=False)
patterns = ["enh_gt_non_gt_sil", "enh_lt_non_lt_sil", "enh_sim_sil_gt_non"]
titles = ["Enh > Non > Sil", "Enh < Non < Sil", "Enh ~ Sil > Non (candidate pattern)"]
top = []
for scope in ["all", "observed_only"]:
    for name in patterns:
        if name == patterns[0]:
            mask = (d.median_enh > d.median_non) & (d.median_non > d.median_sil)
            effect = np.minimum(d.auc_enh_non, d.auc_non_sil)
        elif name == patterns[1]:
            mask = (d.median_enh < d.median_non) & (d.median_non < d.median_sil)
            effect = np.minimum(1 - d.auc_enh_non, 1 - d.auc_non_sil)
        else:
            mask = (
                (d.median_enh > d.median_non)
                & (d.median_sil > d.median_non)
                & (d.q_enh_sil >= 0.05)
            )
            effect = np.minimum(d.auc_enh_non, 1 - d.auc_non_sil)
        if scope == "observed_only":
            mask &= d.imputation_mode.eq("observed")
        z = d[mask].copy()
        z["scope"] = scope
        z["pattern"] = name
        z["weakest_pair_q"] = z[["q_enh_non", "q_non_sil"]].max(axis=1)
        z["weakest_pair_p"] = z[["p_enh_non", "p_non_sil"]].max(axis=1)
        z["min_directional_auc"] = effect[mask]
        z["both_vs_non_significant"] = z.weakest_pair_q < 0.05
        z = z.sort_values(
            ["weakest_pair_q", "weakest_pair_p", "min_directional_auc", "feature"],
            ascending=[True, True, False, True],
        )
        z["pattern_rank"] = np.arange(1, len(z) + 1)
        z.to_csv(T / (scope + "_" + name + "_ranked.tsv"), sep="\t", index=False)
        top.append(z.head(3))
        print(scope, name, len(z), int(z.both_vs_non_significant.sum()), flush=True)
selected = pd.concat(top)
selected.to_csv(T / "top3_each_pattern.tsv", sep="\t", index=False)
plotrows = []
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 10})
for scope in ["all", "observed_only"]:
    for scale in ["nonemvar_percentile", "raw"]:
        fig, axes = plt.subplots(3, 3, figsize=(15, 14))
        fig.subplots_adjust(
            left=0.08, right=0.98, bottom=0.115, top=0.87, hspace=1.0, wspace=0.30
        )
        for ri, (pattern, title) in enumerate(zip(patterns, titles)):
            subset = selected[(selected.scope == scope) & (selected.pattern == pattern)]
            for ci, ax in enumerate(axes[ri]):
                if ci >= len(subset):
                    ax.axis("off")
                    ax.text(
                        0.5,
                        0.5,
                        "No additional qualifying candidate",
                        ha="center",
                        transform=ax.transAxes,
                    )
                    continue
                r = subset.iloc[ci]
                x = matrices[r.condition][r.feature]
                vs = [
                    x[a.EmVar.eq(g)].dropna().to_numpy(float) for g in groups.values()
                ]
                bg = np.sort(vs[1])
                pv = []
                for g, v in zip(groups, vs):
                    q = (
                        np.searchsorted(bg, v, "left") + np.searchsorted(bg, v, "right")
                    ) / (2 * len(bg))
                    q = 2 * q - 1 if r.family == "differential" else q
                    if scale == "nonemvar_percentile":
                        pv.append(q)
                    else:
                        pv.append(v)
                    if scale == "nonemvar_percentile":
                        ids = x[a.EmVar.eq(groups[g])].dropna().index
                        plotrows.extend(
                            dict(
                                scope=scope,
                                pattern=pattern,
                                feature=r.feature,
                                eid=eid,
                                group=g,
                                raw_score=float(raw),
                                display_percentile=float(p),
                            )
                            for eid, raw, p in zip(ids, v, q)
                        )
                b = ax.boxplot(
                    pv,
                    patch_artist=True,
                    showfliers=False,
                    widths=0.55,
                    medianprops={"color": "#222", "linewidth": 1.2},
                )
                for box, col in zip(b["boxes"], ["#c776a5", "#9aadb9", "#56aaa4"]):
                    box.set_facecolor(col)
                    box.set_alpha(0.85)
                # Brackets above whiskers; hidden outliers still contribute to all tests.
                whisk = np.concatenate([line.get_ydata() for line in b["whiskers"]])
                lo = float(whisk.min())
                hi = float(whisk.max())
                span = max(hi - lo, abs(hi) * 0.05, 1e-8)
                for h, (l, rr, pair) in enumerate(
                    [(1, 2, "enh_non"), (2, 3, "non_sil"), (1, 3, "enh_sil")]
                ):
                    y = hi + span * (0.10 + 0.15 * h)
                    ax.plot(
                        [l, l, rr, rr],
                        [y, y + span * 0.025, y + span * 0.025, y],
                        c="#444",
                        lw=0.6,
                    )
                    ax.text(
                        (l + rr) / 2,
                        y + span * 0.045,
                        f'q = {r["q_"+pair]:.3g}',
                        ha="center",
                        fontsize=8,
                    )
                ax.set_ylim(lo - span * 0.07, hi + span * 0.65)
                ax.set_xticks(
                    [1, 2, 3],
                    [f"{g}\n(n={len(v):,})" for g, v in zip(["Enh", "Non", "Sil"], vs)],
                )
                ax.spines[["top", "right"]].set_visible(False)
                label = r.transcription_factor or r.histone_mark or r["Assay title"]
                strand = f" | strand {r.track_strand}" if r.track_strand else ""
                collapse = " | max across targets" if r.max_rows_collapsed > 1 else ""
                txt = f"{ci+1}. {r.output_type} | {r.family}\n{r.biosample_name} | {label}\n{r.imputation_mode}{strand}{collapse}"
                ax.set_title(
                    "\n".join(textwrap.fill(line, 58) for line in txt.split("\n")),
                    fontsize=9,
                    pad=12,
                )
                ax.set_ylabel(
                    (
                        (
                            "Non-emVar signed percentile"
                            if r.family == "differential"
                            else "Non-emVar percentile"
                        )
                        if scale == "nonemvar_percentile"
                        else (
                            "MPRA-oriented raw score"
                            if r.family == "differential"
                            else "Raw score"
                        )
                    ),
                    fontsize=9,
                )
            fig.text(
                0.08, [0.954, 0.66, 0.365][ri], title, fontweight="bold", fontsize=13
            )
        fig.suptitle(
            "AlphaGenome 2: six brain conditions — top 3 per pattern\n"
            + (
                "All available tracks (observed + imputed)"
                if scope == "all"
                else "Observed tracks only; global q-values retained"
            ),
            fontsize=17,
            y=0.995,
        )
        fig.text(
            0.08,
            0.025,
            f"Two-sided Mann–Whitney U (Wilcoxon rank-sum); BH across {ps.size:,} tests ({len(d):,} features × 3 pairs). Tests and median ordering use raw scores.\nRanked by the weaker comparison against Non-emVar. Third pattern requires Enh–Sil q ≥ 0.05; non-significance is not equivalence.\nBoxes: median/IQR; whiskers: 1.5 IQR. Outlier markers hidden; all finite values included. Differential scores aligned with MPRA allele orientation.\nDisplay percentile uses the track-specific Non-emVar mid-CDF; differential display = 2F−1 (not AG1 calibration; zero is the background median).\nGene/site/junction rows are reduced to the signed maximum-absolute value per variant/track. Missing scores excluded, never filled with zero.\nExploratory same-data selection; variants treated as independent; locus dependence and candidate-target count are not adjusted.",
            fontsize=9,
        )
        fn = f"AG2_top3_patterns_{scope}_{scale}"
        fig.savefig(F / (fn + ".pdf"))
        fig.savefig(F / (fn + ".png"), dpi=180)
        plt.close(fig)
pd.DataFrame(plotrows).to_csv(T / "plotted_values.tsv.gz", sep="\t", index=False)
(O / "validation.json").write_text(
    json.dumps(
        dict(
            status="PASS",
            n_features=len(d),
            n_tests=int(ps.size),
            n_excluded=len(skips),
            class_counts=a.EmVar.value_counts().to_dict(),
            n_selected=len(selected),
        ),
        indent=2,
    )
)
print("ANALYSIS COMPLETE", flush=True)
