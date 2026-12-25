"""Reproduce the archived external-locus heatmap from local tables only."""

from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Rectangle, Patch

matplotlib.rcParams.update(
    {"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"}
)

SOURCE_BLOCK_ORDER = [
    "Hatoum: Addiction-rf GWAS lead SNPs",
    "Hatoum: PAU-specific ASSET",
    "Hatoum: PTU-specific ASSET",
    "Hatoum: CUD-specific ASSET",
    "Poore: Externalizing",
    "Poore: Behavioral Disinhibition",
    "Poore: Substance Use Disorders",
]


def locus_heatmap(
    setting: str, target_loci: pd.DataFrame, matches: pd.DataFrame
) -> plt.Figure:
    from matplotlib.patches import Patch

    blocks = list(SOURCE_BLOCK_ORDER)
    block_labels = {
        "Hatoum: Addiction-rf GWAS lead SNPs": "Hatoum:\nAddiction-rf GWAS\nlead SNPs",
        "Hatoum: PAU-specific ASSET": "Hatoum:\nPAU-specific ASSET",
        "Hatoum: PTU-specific ASSET": "Hatoum:\nPTU-specific ASSET",
        "Hatoum: CUD-specific ASSET": "Hatoum:\nCUD-specific ASSET",
        "Poore: Externalizing": "Poore:\nExternalizing",
        "Poore: Behavioral Disinhibition": "Poore:\nBehavioral\nDisinhibition",
        "Poore: Substance Use Disorders": "Poore:\nSubstance Use\nDisorders",
    }
    loci = target_loci["locus_id"].astype(str).tolist()
    fig_h = max(3.6, 0.3 * max(len(loci), 1) + 1.8)
    fig, ax = plt.subplots(figsize=(11.5, fig_h))
    if not loci:
        ax.axis("off")
        ax.text(0.5, 0.5, "No target LAVA loci", ha="center", va="center")
        return fig
    matrix = pd.DataFrame(0, index=loci, columns=blocks, dtype=int)
    for (locus_id, source_block), group in matches.groupby(
        ["locus_id", "source_block"], dropna=False
    ):
        if locus_id not in matrix.index or source_block not in matrix.columns:
            continue
        distance = int(group["distance_to_interval_bp"].min())
        matrix.loc[locus_id, source_block] = (
            3 if distance == 0 else 2 if distance <= 250000 else 1
        )
    cmap = plt.matplotlib.colors.ListedColormap(
        ["#f1f3f5", "#b8d9f0", "#5fa6d8", "#1f5f99"]
    )
    norm = plt.matplotlib.colors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    for row in range(len(loci)):
        for col in range(len(blocks)):
            ax.add_patch(
                Rectangle(
                    (col - 0.5, row - 0.5),
                    1,
                    1,
                    facecolor=cmap(norm(matrix.iloc[row, col])),
                    edgecolor="none",
                    linewidth=0,
                    antialiased=False,
                    rasterized=False,
                )
            )
    ax.set_xlim(-0.5, len(blocks) - 0.5)
    ax.set_ylim(len(loci) - 0.5, -0.5)
    ax.set_aspect("auto")
    ax.set_xticks(
        range(len(blocks)),
        [block_labels.get(block, block) for block in blocks],
        fontsize=8,
    )
    ax.tick_params(axis="x", pad=8)
    ax.set_yticks(range(len(loci)), loci, fontsize=8)
    ax.set_xlabel("External locus set")
    ax.set_ylabel("GRCh37 LAVA locus")
    ax.set_title(f"{setting}: external lead-locus proximity")
    fig.legend(
        handles=[
            Patch(facecolor="#f1f3f5", label="No lead within ±500 kb"),
            Patch(facecolor="#b8d9f0", label="250–500 kb outside interval"),
            Patch(facecolor="#5fa6d8", label="≤250 kb outside interval"),
            Patch(facecolor="#1f5f99", label="Inside LAVA interval"),
        ],
        title="Closest external lead",
        loc="lower center",
        bbox_to_anchor=(0.5, 0.01),
        ncol=2,
        fontsize=8,
        title_fontsize=8,
    )
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


def main():
    root = Path(__file__).resolve().parents[1]
    tables = root / "tables/external_locus_1000g_eur_option2"
    out = root / "plots/regenerated"
    targets = pd.read_csv(
        tables / "target_lava_loci.tsv", sep="\t", dtype={"locus_id": str}
    )
    matches = pd.read_csv(
        tables / "external_locus_matches.tsv", sep="\t", dtype={"locus_id": str}
    )
    assert targets.locus_id.is_unique
    assert matches.locus_id.isin(targets.locus_id).all()
    assert matches.source_block.isin(SOURCE_BLOCK_ORDER).all()
    assert matches.distance_to_interval_bp.between(0, 500000).all()
    fig = locus_heatmap(
        "1000g_eur \u00b7 Option 2 \u00b7 Locus-level", targets, matches
    )
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(
            out / f"external_locus_overlap_heatmap_1000g_eur_option2.{ext}", dpi=220
        )
    plt.close(fig)
    print(
        f"PASS: {len(targets)} loci, {len(matches)} external matches; local tables only"
    )
    draw_substance_specific(tables, out)


def draw_substance_specific(tables, out):
    substances = ["Alcohol", "Smoking", "Cannabis"]
    groups = [
        pd.read_csv(
            tables / f"external_locus_overlap_{s.lower()}_specific_targets.tsv",
            sep="\t",
            dtype={"locus_id": str},
        )
        for s in substances
    ]
    targets = pd.concat(groups, ignore_index=True)
    matches = pd.concat(
        [
            pd.read_csv(
                tables / f"external_locus_overlap_{s.lower()}_specific_matches.tsv",
                sep="\t",
                dtype={"locus_id": str},
            )
            for s in substances
        ],
        ignore_index=True,
    )
    presence = pd.read_csv(
        tables / "external_locus_overlap_substance_specific_combined_presence.tsv",
        sep="\t",
        dtype={"locus_id": str},
    ).set_index("locus_id")
    assert (
        targets.locus_id.is_unique
        and targets.locus_id.tolist() == presence.index.tolist()
    )
    expected = pd.DataFrame(0, index=targets.locus_id, columns=SOURCE_BLOCK_ORDER)
    for locus, block in matches.loc[
        matches.distance_to_interval_bp.le(500000), ["locus_id", "source_block"]
    ].itertuples(index=False, name=None):
        expected.loc[locus, block] = 1
    assert (expected.to_numpy() == presence[SOURCE_BLOCK_ORDER].to_numpy()).all()
    colors = ["#f1f3f5", "#b0d082", "#6a8d4d", "#314d41"]
    fig = locus_heatmap("Substance-specific loci", targets, matches)
    ax = fig.axes[0]
    assert len(ax.patches) == len(targets) * len(SOURCE_BLOCK_ORDER)
    for row, target in enumerate(targets.itertuples()):
        for col, block in enumerate(SOURCE_BLOCK_ORDER):
            value = (
                substances.index(target.substance) + 1
                if presence.loc[target.locus_id, block]
                else 0
            )
            ax.patches[row * len(SOURCE_BLOCK_ORDER) + col].set_facecolor(colors[value])
    ax.set_yticks(
        range(len(targets)),
        [f"{row.substance} | {row.locus_id}" for row in targets.itertuples()],
        fontsize=8,
    )
    boundary = 0
    for group in groups[:-1]:
        boundary += len(group)
        ax.axhline(boundary - 0.5, color="#202020", linewidth=1.8)
    for legend in list(fig.legends):
        legend.remove()
    fig.legend(
        handles=[Patch(facecolor=colors[0], label="No lead within ±500 kb")]
        + [
            Patch(facecolor=colors[i], label=f"{s}-specific: lead within ±500 kb")
            for i, s in enumerate(substances, 1)
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.01),
        ncol=2,
        fontsize=9,
    )
    ax.set_title("Substance-specific loci: external lead within LAVA interval ±500 kb")
    fig.tight_layout(rect=(0, 1.0 / fig.get_figheight(), 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(
            out
            / f"external_locus_overlap_substance_specific_combined_1000g_eur_option2.{ext}",
            dpi=220,
            bbox_inches="tight",
        )
    plt.close(fig)
    print(
        f"PASS: {len(targets)} substance-specific loci, {len(targets)*7} vector cells"
    )


if __name__ == "__main__":
    main()
