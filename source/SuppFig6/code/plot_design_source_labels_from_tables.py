"""Reproduce MPRA design-source stacked bars from packaged tables only."""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

LABEL_ORDER = (
    "pleiotropic",
    "alcohol-specific",
    "smoking-specific",
    "cannabis-specific",
    "nodecision",
)
LABEL_COLORS = {
    "pleiotropic": "#b4442f",
    "alcohol-specific": "#6b8e23",
    "smoking-specific": "#5277a3",
    "cannabis-specific": "#7a5aa6",
    "nodecision": "#a8a8a8",
}


def source_figure(variants: pd.DataFrame) -> plt.Figure:
    counts = (
        variants.groupby(["mpra_traits", "biological_label"])["eid"]
        .nunique()
        .unstack(fill_value=0)
    )
    columns = [label for label in LABEL_ORDER if label in counts.columns]
    counts = counts.reindex(columns=columns, fill_value=0)
    fig, ax = plt.subplots(figsize=(7.8, 4.5))
    bottom = pd.Series(0, index=counts.index, dtype=float)
    for label in columns:
        ax.bar(
            counts.index,
            counts[label],
            bottom=bottom,
            color=LABEL_COLORS[label],
            label=label,
        )
        bottom += counts[label]
    ax.set_ylabel("Functional emVars")
    ax.set_title("MPRA design source by biological label")
    ax.tick_params(axis="x", rotation=25)
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e7eb", linewidth=0.8)
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


def main():
    root = Path(__file__).resolve().parents[1]
    tables = root / "tables/design_source_labels_1000g_eur_option2"
    out = root / "plots/regenerated"
    variants = pd.read_csv(tables / "variant_biological_labels.tsv", sep="\t")
    counts = pd.read_csv(tables / "source_by_biological_label_counts.tsv", sep="\t")
    expected = (
        variants.groupby(["mpra_traits", "biological_label"])
        .eid.nunique()
        .rename("n_functional_emvars")
        .reset_index()
    )
    pd.testing.assert_frame_equal(counts, expected)
    assert variants.eid.is_unique and counts.n_functional_emvars.sum() == len(variants)
    fig = source_figure(variants)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(
            out / f"mpra_design_source_by_biological_label_1000g_eur_option2.{ext}",
            dpi=220,
            bbox_inches="tight",
        )
    plt.close(fig)
    print(f"PASS: {len(variants)} functional emVars, local tables only")


if __name__ == "__main__":
    main()
