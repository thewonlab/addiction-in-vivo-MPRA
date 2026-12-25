"""Package existing enrichment results optionally; draw from local tables only."""

from pathlib import Path
import argparse
import hashlib
import json
import shutil
import textwrap
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "tables/pleiotropic_go"
OUT = ROOT / "plots/regenerated"
RUNS = [
    ("herring_annotated", "Herring / annotated background"),
    ("herring_matched", "Herring / Herring background"),
    ("eqtl_union_annotated", "eQTL-tested union / annotated background"),
    ("eqtl_union_matched", "eQTL-tested union / eQTL background"),
]
COLORS = {
    "GO:BP": "#287a65",
    "GO:MF": "#b76b35",
    "GO:CC": "#77717e",
    "KEGG": "#b64566",
    "REAC": "#3586a6",
}


def prepare():
    source = (
        ROOT.parents[1]
        / "Results/pooling_scheme_3/Gene_Biology_analysis/Gene_vs_Pleiotropic/explore/d09_08_26"
    )
    go = source / "dashboards/1000g_eur/go"
    dashboard = source / "dashboard_outputs/1000g_eur/option_2/locus"
    manifest = []

    def copy(src, dest):
        target = TABLES / dest
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, target)
        digest = hashlib.sha256(src.read_bytes()).hexdigest()
        assert hashlib.sha256(target.read_bytes()).hexdigest() == digest
        manifest.append(dict(source=str(src), table=str(dest), sha256=digest))

    for src in (dashboard / "downstream/tables").glob("go_*"):
        copy(src, Path("dashboard") / src.name)
    copy(
        dashboard / "gene_analysis/gene_sets/pleiotropic_genes.txt",
        "dashboard/query_symbols.txt",
    )
    for run, _ in RUNS:
        for src in (go / "four_enrichments" / run).iterdir():
            if src.suffix in (".tsv", ".txt", ".json"):
                copy(src, Path(run) / src.name)
    for sub in ("queries", "audit"):
        for src in (go / sub).iterdir():
            if src.is_file():
                copy(src, Path(sub) / src.name)
    for rel in (
        "README.md",
        "four_enrichments/README.md",
        "four_enrichments/summary.tsv",
        "four_enrichments/validation.json",
    ):
        copy(go / rel, Path("source_notes") / rel)
    pd.DataFrame(manifest).to_csv(TABLES / "source_manifest.tsv", sep="\t", index=False)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(
            OUT / f"{name}.{ext}", dpi=180, bbox_inches="tight", facecolor="white"
        )
    plt.close(fig)


def draw():
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42}
    )
    top = pd.read_csv(TABLES / "dashboard/go_top.tsv", sep="\t")
    all_go = pd.read_csv(TABLES / "dashboard/go_all_terms.tsv.gz", sep="\t")
    expected = (
        all_go.sort_values(["source", "p_value", "native"]).groupby("source").head(4)
    )
    assert set(top.native) == set(expected.native)
    assert (top.p_value < 0.05).all() and (top.term_size <= 800).all()
    plot = top.assign(score=-np.log10(top.p_value.clip(lower=1e-300))).sort_values(
        "score"
    )
    fig, ax = plt.subplots(figsize=(8.4, 5.2))
    palette = {"GO:BP": "#4C78A8", "GO:MF": "#F58518", "GO:CC": "#54A24B"}
    ax.barh(
        plot.source + " \N{MIDDLE DOT} " + plot.name.str.slice(0, 72),
        plot.score,
        color=[palette[s] for s in plot.source],
    )
    ax.set_xlabel("-log10(g:Profiler adjusted p-value)")
    ax.set_title("GO enrichment: term size <= 800")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", color="#e5e7eb")
    ax.set_axisbelow(True)
    fig.tight_layout()
    save(fig, "pleiotropic_GO_dashboard_1000g_eur_option2_locus")
    checks = [{"run": "dashboard", "plotted_terms": len(top)}]
    frames = {}
    for run, _ in RUNS:
        directory = TABLES / run
        all_terms = pd.read_csv(directory / "all_tested_terms.tsv", sep="\t")
        kept = pd.read_csv(directory / "significant_term_size_le800.tsv", sep="\t")
        expected = all_terms.loc[
            (all_terms.p_value < 0.05)
            & all_terms.significant
            & (all_terms.term_size <= 800)
        ]
        assert set(kept.term_id) == set(expected.term_id)
        query = set((directory / "query_ensembl.txt").read_text().splitlines())
        if run.endswith("matched"):
            assert query <= set(
                (directory / "background_ensembl.txt").read_text().splitlines()
            )
            assert query == set(
                (TABLES / run.replace("matched", "annotated") / "query_ensembl.txt")
                .read_text()
                .splitlines()
            )
        frames[run] = (kept, len(query))
        checks.append(
            dict(
                run=run,
                input_genes=len(query),
                significant_terms=len(kept),
                significant_GO_terms=int(kept.source.str.startswith("GO:").sum()),
            )
        )
    for go_only, runs, name in [
        (True, RUNS, "pleiotropic_GO_expression_filtered_four_comparisons"),
        (True, RUNS[2:], "pleiotropic_GO_eQTL_expressed_background_comparison"),
        (False, RUNS, "pleiotropic_GO_KEGG_Reactome_filtered_four_comparisons"),
    ]:
        fig, axes = plt.subplots(
            len(runs) // 2,
            2,
            figsize=(20, 7.5 * (len(runs) // 2)),
            layout="constrained",
            squeeze=False,
        )
        max_score = 1.5
        for ax, (run, title) in zip(axes.flat, runs):
            kept, n = frames[run]
            if go_only:
                kept = kept.loc[kept.source.str.startswith("GO:")]
            top = kept.sort_values(["p_value", "term_id"]).head(12).iloc[::-1]
            ax.set_title(
                f"{title}\n{n} input genes; {len(kept)} significant terms",
                fontsize=13,
                pad=14,
            )
            if top.empty:
                ax.text(
                    0.5,
                    0.5,
                    "No significant terms",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                )
                ax.set_yticks([])
            else:
                scores = -np.log10(top.p_value.clip(lower=1e-300))
                max_score = max(max_score, float(scores.max()) * 1.08)
                labels = [textwrap.fill(n, 38) for n in top.term_name]
                heights = np.array(
                    [max(1.0, 0.48 * (label.count("\n") + 1)) for label in labels]
                )
                positions = np.cumsum(heights) - heights / 2
                ax.barh(
                    positions,
                    scores,
                    color=[COLORS[s] for s in top.source],
                    height=0.65,
                )
                ax.set_yticks(positions, labels, fontsize=9)
                ax.set_ylim(min(0, heights.sum() - 12), heights.sum() + 0.3)
            ax.set_xlabel("-log10(g:SCS-adjusted p)")
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_axisbelow(True)
            ax.grid(axis="x", alpha=0.18)
        for ax in axes.flat:
            ax.set_xlim(0, max_score)
        label = "GO" if go_only else "GO, KEGG and Reactome"
        fig.suptitle(
            f"{label} | adjusted p < 0.05; term size <= 800\nTop 12 terms per analysis",
            fontsize=17,
        )
        fig.legend(
            handles=[
                Patch(color=c, label=s)
                for s, c in COLORS.items()
                if not go_only or s.startswith("GO:")
            ],
            loc="outside lower center",
            ncol=5,
            frameon=False,
        )
        fig.canvas.draw()
        for ax in axes.flat:
            boxes = [
                label.get_window_extent(fig.canvas.get_renderer())
                for label in ax.get_yticklabels()
            ]
            assert all(
                a.y1 < b.y0 for a, b in zip(boxes, boxes[1:])
            ), "GO label overlap"
        save(fig, name)
    (OUT / "pleiotropic_GO_plot_validation.json").write_text(
        json.dumps(checks, indent=2) + "\n"
    )
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare-from-upstream", action="store_true")
    if parser.parse_args().prepare_from_upstream:
        prepare()
    draw()
