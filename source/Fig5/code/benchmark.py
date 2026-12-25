"""Replot held-out scores, AG2 tracks, and allele-direction agreement without model refitting."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score

plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 9,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
base = Path(__file__).resolve().parents[1]
ext = base.parent / "SuppFig7"


def read(name):
    return pd.read_csv(base / "tables" / name, sep="\t")


def save(fig, name, supp=False):
    fig.tight_layout()
    fig.savefig(
        (ext if supp else base) / "plots" / (name + ".pdf"), bbox_inches="tight"
    )
    plt.close(fig)


sil, non, enh = "#64bfbe", "#c6c6c6", "#9c539e"
values = read("plotted_values.tsv.gz")
meta = read("top3_each_pattern.tsv")
for k, region in enumerate(["frontal cortex", "parietal lobe"]):
    fig, axes = plt.subplots(1, 2, figsize=(5.5, 3.4))
    for ax, assay in zip(axes, ["DNASE", "CHIP_HISTONE"]):
        r = meta[
            (meta.scope == "all")
            & (meta.output_type == assay)
            & (meta.biosample_name == region)
        ].iloc[0]
        v = values[(values.scope == "all") & (values.feature == r.feature)]
        arr = [v.loc[v.group == g, "raw_score"].dropna() for g in ("sil", "non", "enh")]
        assert list(map(len, arr)) == [790, 2793, 732]
        bp = ax.boxplot(
            arr,
            patch_artist=True,
            widths=0.62,
            showfliers=False,
            medianprops={"color": "#444444", "lw": 2},
        )
        for b, c in zip(bp["boxes"], [sil, non, enh]):
            b.set(facecolor=c, edgecolor=c)
        ax.set_xticks(
            [1, 2, 3], ["Silencing", "Non-emVar", "Enhancing"], rotation=35, ha="right"
        )
        ax.set_title(
            f"{r.histone_mark if assay!='DNASE' else 'DNase'} · {region}\nP = {r.p_non_sil:.3g} / {r.p_enh_non:.3g}",
            fontsize=9,
        )
        ax.set_ylabel("Predicted score")
    save(fig, "AG2_" + region.replace(" ", "_"), k)
d = read("ROC_test_predictions.tsv.gz")
m = read("classification_metrics.tsv")
out = []
for i, comp in enumerate(
    ["Enhancing vs Non-emVar", "Silencing vs Non-emVar", "Enhancing vs Silencing"]
):
    g = d[(d.comparison == comp) & ~d.model.str.contains("K562|HepG2")]
    scores = m[
        (m.comparison == comp) & (m.fold == "pooled") & m.model.isin(g.model)
    ].sort_values("AUROC", ascending=False)
    assert len(scores) == 9
    fig, (roc, ax) = plt.subplots(
        1, 2, figsize=(15, 3.8), gridspec_kw={"width_ratios": [1, 3]}
    )
    roc.plot([0, 1], [0, 1], "--", color=non)
    for j, r in enumerate(scores.itertuples()):
        v = g[g.model == r.model]
        auc = roc_auc_score(v.y, v.score)
        assert abs(auc - r.AUROC) < 1e-8 and len(v) == r.n and v.variant_id.is_unique
        out.append([comp, r.model, len(v), auc])
        f, t, _ = roc_curve(v.y, v.score)
        c = next(
            c
            for prefix, c in [
                ("AG Ridge", "#305f99"),
                ("AG embedding", "#7db9ed"),
                ("AG fine", "#192b59"),
                ("AG tracks", "#5681c2"),
                ("Chrom", "#e79055"),
                ("Leg", "#80c660"),
            ]
            if r.model.startswith(prefix)
        )
        name = (
            r.model.replace(" → ", " ")
            .replace("Ridge", "logRD")
            .replace("embedding", "probing")
            .replace(" S-cls", "")
            .replace("Logistic", "LR")
            .replace("LASSO", "LR")
        )
        roc.plot(f, t, ls="--" if "LR" in name else "-", color=c, label=name, lw=1.4)
        if not j % 2:
            ax.axvspan(j - 0.5, j + 0.5, color="#f6f6f6")
        for y, col in enumerate([(non, enh), (non, sil), (sil, enh)][i]):
            a = v.loc[v.y == y, "score"].values
            x = j + (-0.15 if not y else 0.15)
            body = ax.violinplot(a, [x], widths=0.28, showextrema=False, points=200)[
                "bodies"
            ][0]
            body.set(facecolor=col, edgecolor="none", alpha=1)
            q = np.quantile(a, [0.25, 0.5, 0.75])
            ax.vlines(x, q[0], q[2], color="#777777", lw=2)
            ax.plot(x, q[1], "w_", ms=4)
        ax.text(j, 1.04, f"{auc:.3f}", ha="center")
        ax.text(j, -0.055, name.replace(" ", "\n"), ha="center", va="top", color=c)
    roc.set(xlabel="False positive rate", ylabel="True positive rate", title=comp)
    roc.legend(fontsize=6, frameon=False, loc="lower right")
    ax.set(xlim=(-0.5, 8.5), ylim=(0, 1), xticks=[], ylabel="Predicted score")
    ax.text(-0.55, 1.04, "AUROC", ha="right")
    ax.grid(axis="y", ls="--", alpha=0.4)
    save(fig, comp.replace(" ", "_"), i == 2)
pd.DataFrame(out, columns=["comparison", "model", "n", "AUROC"]).to_csv(
    base / "plots/checked_auroc.tsv", sep="\t", index=False
)
ci = read("concordance_Wilson_CI.tsv").query("scheme==3")
v = read("plotted_variants_3fold.tsv.gz")
fig, axes = plt.subplots(
    1, 4, figsize=(12, 3), gridspec_kw={"width_ratios": [1.35, 1, 1, 1]}
)
for i, s in enumerate(["Silencing", "Inactive", "Enhancing"]):
    for flag, color in [(False, "#a6bac7"), (True, "#e4b14a")]:
        a = v[(v.bin3 == i) & (v.sig == flag) & v.valid_sign]
        r = ci[(ci.bin == i) & (ci.sig_allelic == flag)].iloc[0]
        assert len(a) == r.n and ((a.truth * a.prediction) > 0).sum() == r.agree
        x = i + (0.17 if flag else -0.17)
        axes[0].bar(
            x,
            r.concordance,
            width=0.34,
            color=color,
            yerr=[[r.concordance - r.ci_low], [r.ci_high - r.concordance]],
            capsize=2,
        )
        axes[0].text(
            x, r.ci_high + 0.01, f"{r.concordance:.1%}", ha="center", fontsize=7
        )
    ax = axes[i + 1]
    ax.scatter(
        a.truth,
        a.prediction,
        c=np.where(a.agree, "#e4b14a", "#a6bac7"),
        s=3,
        alpha=0.45,
    )
    ax.set(
        title=f"{s} ({r.concordance:.1%})",
        xlim=(-0.8, 0.8),
        ylim=(-0.3, 0.3),
        xlabel="MPRA logFC (A1 − A2)",
    )
    ax.grid(ls="--", alpha=0.4)
axes[1].set_ylabel("Predicted logRD (A1 − A2)")
axes[0].set(ylim=(0.4, 0.82), ylabel="Direction concordance")
axes[0].set_xticks(range(3), ["Silencing", "Inactive", "Enhancing"])
axes[0].axhline(0.5, color="grey", ls="--")
save(fig, "allelic_direction")
