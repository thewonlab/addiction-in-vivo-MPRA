"""Redraw the option-2 LAVA river using only packaged SuppFig6 tables.

Drawing helpers copied unchanged from the original d08 pleiotropic_dashboard.py.
"""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.path as mpath
import pandas as pd

SOURCE_COLORS = {
    "Alcohol": "#b0d082",
    "Smoking": "#6a8d4d",
    "Cannabis": "#314d41",
    "Multisource": "#8A63B0",
}
LABEL_COLORS = {
    "pleiotropic": "#b4442f",
    "specific": "#4f6478",
    "nodecision": "#a8a8a8",
    "other": "#d1b261",
}


def _flow_layout_blocks(
    totals: dict[str, int], order: list[str], gap_frac: float = 0.055
) -> dict[str, tuple[float, float]]:
    total = sum(totals.get(item, 0) for item in order)
    if total <= 0:
        return {}
    gap = total * gap_frac
    full_height = total + gap * (len(order) - 1)
    top = full_height
    blocks = {}
    for item in order:
        height = totals.get(item, 0)
        blocks[item] = (top - height, top)
        top -= height + gap
    return blocks


def _add_flow(
    ax: plt.Axes,
    x0: float,
    x1: float,
    y0a: float,
    y0b: float,
    y1a: float,
    y1b: float,
    color: str,
    alpha: float = 0.62,
) -> None:
    path_cls = mpath.Path
    dx = x1 - x0
    verts = [
        (x0, y0b),
        (x0 + dx * 0.45, y0b),
        (x1 - dx * 0.45, y1b),
        (x1, y1b),
        (x1, y1a),
        (x1 - dx * 0.45, y1a),
        (x0 + dx * 0.45, y0a),
        (x0, y0a),
        (x0, y0b),
    ]
    codes = [
        path_cls.MOVETO,
        path_cls.CURVE4,
        path_cls.CURVE4,
        path_cls.CURVE4,
        path_cls.LINETO,
        path_cls.CURVE4,
        path_cls.CURVE4,
        path_cls.CURVE4,
        path_cls.CLOSEPOLY,
    ]
    ax.add_patch(
        mpatches.PathPatch(
            path_cls(verts, codes), facecolor=color, edgecolor="none", alpha=alpha
        )
    )


def _draw_river(
    ax: plt.Axes,
    flow_counts: pd.DataFrame,
    left_col: str,
    right_col: str,
    value_col: str,
    left_order: list[str],
    right_order: list[str],
    left_title: str,
    right_title: str,
    title: str,
    right_colors: dict[str, str] | None = None,
    right_unique_counts: dict[str, int] | None = None,
) -> None:
    ax.axis("off")
    flow_counts = flow_counts[flow_counts[value_col].gt(0)].copy()
    if flow_counts.empty:
        ax.text(0.5, 0.5, "No flows to plot", ha="center", va="center")
        return

    left_totals = flow_counts.groupby(left_col)[value_col].sum().to_dict()
    right_totals = flow_counts.groupby(right_col)[value_col].sum().to_dict()
    left_order = [x for x in left_order if left_totals.get(x, 0) > 0]
    right_order = [x for x in right_order if right_totals.get(x, 0) > 0]
    left_blocks = _flow_layout_blocks(left_totals, left_order)
    right_blocks = _flow_layout_blocks(right_totals, right_order)
    if not left_blocks or not right_blocks:
        ax.text(0.5, 0.5, "No flows to plot", ha="center", va="center")
        return

    left_cursor = {key: left_blocks[key][1] for key in left_order}
    right_cursor = {key: right_blocks[key][1] for key in right_order}
    count_lookup = {
        (row[left_col], row[right_col]): int(row[value_col])
        for _, row in flow_counts.iterrows()
    }
    left_segments = {}
    for left in left_order:
        for right in right_order:
            count = count_lookup.get((left, right), 0)
            if count <= 0:
                continue
            top = left_cursor[left]
            bottom = top - count
            left_cursor[left] = bottom
            left_segments[(left, right)] = (bottom, top)

    right_segments = {}
    for right in right_order:
        for left in left_order:
            count = count_lookup.get((left, right), 0)
            if count <= 0:
                continue
            top = right_cursor[right]
            bottom = top - count
            right_cursor[right] = bottom
            right_segments[(left, right)] = (bottom, top)

    x0, x1 = 0.18, 0.82
    bar_width = 0.045
    for left in left_order:
        for right in right_order:
            count = count_lookup.get((left, right), 0)
            if count <= 0:
                continue
            y0a, y0b = left_segments[(left, right)]
            y1a, y1b = right_segments[(left, right)]
            _add_flow(
                ax,
                x0 + bar_width / 2,
                x1 - bar_width / 2,
                y0a,
                y0b,
                y1a,
                y1b,
                SOURCE_COLORS.get(left, "#999999"),
            )

    label_colors = {
        "Pleiotropic": LABEL_COLORS["pleiotropic"],
        "Specific": LABEL_COLORS["specific"],
        "No consensus": LABEL_COLORS["nodecision"],
        "Unknown": LABEL_COLORS["other"],
    }
    label_colors.update(right_colors or {})
    for left in left_order:
        y0, y1 = left_blocks[left]
        ax.add_patch(
            mpatches.Rectangle(
                (x0 - bar_width / 2, y0),
                bar_width,
                y1 - y0,
                color=SOURCE_COLORS.get(left, "#999999"),
                ec="none",
            )
        )
        ax.text(
            x0 - 0.04,
            (y0 + y1) / 2,
            f"{left}\n{left_totals.get(left, 0):,}",
            ha="right",
            va="center",
            fontsize=8.4,
        )

    for right in right_order:
        y0, y1 = right_blocks[right]
        ax.add_patch(
            mpatches.Rectangle(
                (x1 - bar_width / 2, y0),
                bar_width,
                y1 - y0,
                color=label_colors.get(right, "#999999"),
                ec="none",
            )
        )
        count_text = (
            f"{right_unique_counts[right]:,} unique loci"
            if right_unique_counts is not None
            else f"{right_totals.get(right, 0):,}"
        )
        ax.text(
            x1 + 0.04,
            (y0 + y1) / 2,
            f"{right}\n{count_text}",
            ha="left",
            va="center",
            fontsize=8.4,
        )

    total_height = max(
        max(y for _, y in left_blocks.values()),
        max(y for _, y in right_blocks.values()),
    )
    ax.text(
        x0,
        total_height * 1.045,
        left_title,
        ha="center",
        va="bottom",
        fontsize=9.6,
        weight="bold",
    )
    ax.text(
        x1,
        total_height * 1.045,
        right_title,
        ha="center",
        va="bottom",
        fontsize=9.6,
        weight="bold",
    )
    ax.text(
        0.5,
        total_height * 1.13,
        title,
        ha="center",
        va="bottom",
        fontsize=12.0,
        weight="bold",
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(-total_height * 0.08, total_height * 1.20)


def main():
    root = Path(__file__).resolve().parents[1]
    tables = root / "tables/lava_river_1000g_eur_option2"
    out = root / "plots/regenerated"
    counts = pd.read_csv(tables / "flow_counts.tsv", sep="\t")
    memberships = pd.read_csv(tables / "locus_source_memberships.tsv", sep="\t")
    unique = pd.read_csv(tables / "unique_locus_counts.tsv", sep="\t")
    expected = (
        memberships.groupby(["source_group", "label_pretty"])
        .LOC.nunique()
        .rename("n_lava_locus_memberships")
        .reset_index()
    )
    pd.testing.assert_frame_equal(counts, expected)
    pd.testing.assert_series_equal(
        unique.set_index("label_pretty").n_unique_loci.sort_index(),
        memberships.groupby("label_pretty")
        .LOC.nunique()
        .rename("n_unique_loci")
        .sort_index(),
    )
    specific = ["Alcohol-specific", "Smoking-specific", "Cannabis-specific"]
    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    _draw_river(
        ax,
        counts,
        left_col="source_group",
        right_col="label_pretty",
        value_col="n_lava_locus_memberships",
        left_order=["Alcohol", "Smoking", "Cannabis", "Multisource"],
        right_order=specific + ["No consensus", "Pleiotropic"],
        right_unique_counts=unique.set_index("label_pretty").n_unique_loci.to_dict(),
        right_colors={v: SOURCE_COLORS[v.removesuffix("-specific")] for v in specific},
        left_title="Original GWAS source",
        right_title="LAVA locus label",
        title="1000g_eur \u00b7 Option 2 \u00b7 Locus-level: original GWAS source to LAVA locus label",
    )
    fig.text(
        0.5,
        0.025,
        "Flow widths count locus \u00d7 source memberships; right-hand counts show unique loci (deduplicated across sources).",
        ha="center",
        fontsize=8.5,
        color="#4B5563",
    )
    fig.tight_layout()
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(
            out / f"lava_locus_source_river_1000g_eur_option2.{ext}",
            dpi=220,
            bbox_inches="tight",
        )
    plt.close(fig)
    print("PASS: river regenerated from local tables only")


if __name__ == "__main__":
    main()
