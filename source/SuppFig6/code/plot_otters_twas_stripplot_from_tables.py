"""Horizontal TWAS Z strips retain the FDR-induced gap around zero."""

from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "plots/regenerated"
P.mkdir(parents=True, exist_ok=True)
TABLES = ROOT / "tables/otters_twas_stripplot"
SOURCE = TABLES / "plot_input.tsv"
STEM = "otters_twas_z_fdr05_stripplot_by_substance_top_bottom5"
d = pd.read_csv(SOURCE, sep="\t", float_precision="round_trip")
assert (
    len(d) == 1523 and d["TWAS.FDR"].lt(0.05).all() and np.isfinite(d["TWAS.Z"]).all()
)
assert not d.duplicated(["substance", "ID"]).any()
traits = ["alcohol", "smoking", "cannabis"]
colors = {"alcohol": "#8A4F2A", "smoking": "#2F6B4F", "cannabis": "#3E5E9A"}
rng = np.random.default_rng(20260924)
points = []
annotations = []
for i, trait in enumerate(traits):
    g = d[d.substance.eq(trait)].sort_values(["TWAS.Z", "ID"]).copy()
    g["strip_center"] = 2 - i
    g["plot_y"] = 2 - i + rng.uniform(-0.115, 0.115, len(g))
    points.append(g)
    for side, ascending in [("bottom", True), ("top", False)]:
        z = g.sort_values(["TWAS.Z", "ID"], ascending=[ascending, True]).head(5).copy()
        z["extreme"] = side
        z["rank"] = np.arange(1, 6)
        annotations.append(z)
pts = pd.concat(points, ignore_index=True)
ann = pd.concat(annotations, ignore_index=True)
# Common linear x-axis. Separate text lanes leave all data at their true Z values.
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)
fig, ax = plt.subplots(figsize=(17, 9.5))
fig.subplots_adjust(left=0.105, right=0.98, top=0.855, bottom=0.19)
ax.set_xlim(-19, 30)
ax.set_ylim(-0.65, 2.64)
ax.set_axisbelow(True)
ax.xaxis.set_major_locator(MultipleLocator(5))
ax.xaxis.grid(True, color="#e9e9e9", lw=0.6)
ax.axvline(0, color="#666666", ls="--", lw=1)
for i, trait in enumerate(traits):
    center = 2 - i
    color = colors[trait]
    g = pts[pts.substance.eq(trait)]
    ax.axhspan(center - 0.15, center + 0.15, color=color, alpha=0.035, zorder=0)
    ax.scatter(
        g["TWAS.Z"],
        g.plot_y,
        s=16,
        color=color,
        alpha=0.35,
        edgecolors="none",
        zorder=2,
    )
    for side in ["bottom", "top"]:
        z = ann[ann.substance.eq(trait) & ann.extreme.eq(side)].sort_values(
            ["TWAS.Z", "ID"]
        )
        actual = z["TWAS.Z"].to_numpy()
        # Spread label x coordinates within each tail to prevent text collisions.
        spacing = 2.5
        label_x = actual.copy()
        for j in range(1, len(label_x)):
            label_x[j] = max(label_x[j], label_x[j - 1] + spacing)
        label_x -= label_x.mean() - actual.mean()
        if label_x.min() < -17.5:
            label_x += -17.5 - label_x.min()
        if label_x.max() > 28:
            label_x -= label_x.max() - 28
        label_y = center + 0.30 if side == "top" else center - 0.25
        for (_, r), lx in zip(z.iterrows(), label_x):
            ax.scatter(
                r["TWAS.Z"],
                r.plot_y,
                s=38,
                color=color,
                edgecolor="white",
                linewidth=0.65,
                zorder=4,
            )
            ax.annotate(
                r.gene,
                xy=(r["TWAS.Z"], r.plot_y),
                xytext=(lx, label_y),
                ha="left" if side == "top" else "right",
                va="bottom" if side == "top" else "top",
                rotation=35,
                fontsize=10.5,
                color="#252525",
                arrowprops=dict(arrowstyle="-", color=color, lw=0.75, alpha=0.85),
                zorder=5,
            )
ax.set_yticks(
    [2, 1, 0],
    [f"{t.capitalize()}\nn = {len(d[d.substance.eq(t)]):,}" for t in traits],
    fontsize=13,
)
ax.tick_params(axis="y", length=0, pad=14)
ax.set_xlabel("MetaBrain OTTERS TWAS Z", fontsize=14, labelpad=12)
for side in ["top", "right", "left"]:
    ax.spines[side].set_visible(False)
ax.spines["bottom"].set_color("#aaaaaa")
fig.text(0.105, 0.947, "OTTERS TWAS scores by substance", fontsize=23, weight="bold")
fig.text(
    0.105,
    0.899,
    "All FDR < 0.05 results; highest 5 and lowest 5 signed-Z genes annotated per substance",
    fontsize=13,
)
fig.text(
    0.105,
    0.071,
    "Each dot is one gene–trait result; vertical jitter separates overlapping points. The gap around zero reflects FDR selection.",
    fontsize=11,
)
fig.text(
    0.105,
    0.037,
    "1,523 results (1,429 unique genes); no MPRA, IDE or coloc filter. Gene labels are repositioned; point coordinates are unchanged.",
    fontsize=10.5,
    color="#555555",
)
assert (
    pts["TWAS.Z"].between(*ax.get_xlim()).all()
), "Points would be clipped by reference x limits"
for ext in ["pdf", "png"]:
    fig.savefig(P / f"{STEM}.{ext}", dpi=180, facecolor="white")
plt.close(fig)
pts[["substance", "gene", "ID", "TWAS.Z", "TWAS.P", "TWAS.FDR", "plot_y"]].to_csv(
    TABLES / "points.tsv", sep="\t", index=False
)
ann[
    ["substance", "extreme", "rank", "gene", "ID", "TWAS.Z", "TWAS.P", "TWAS.FDR"]
].to_csv(TABLES / "annotated_genes.tsv", sep="\t", index=False)
old = pd.read_csv(TABLES / "reference_annotated_genes.tsv", sep="\t")
assert set(zip(ann.substance, ann.extreme, ann["rank"], ann.ID)) == set(
    zip(old.substance, old.extreme, old["rank"], old.ID)
)
assert pts.groupby("substance").size().to_dict() == {
    "alcohol": 880,
    "cannabis": 126,
    "smoking": 517,
}
(TABLES / "validation.json").write_text(
    json.dumps(
        dict(
            points=len(pts),
            annotations=len(ann),
            same_top_bottom_genes_as_reference=True,
            linear_signed_z_axis=True,
            no_additional_filter=True,
            source=str(SOURCE.relative_to(ROOT)),
            source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        ),
        indent=2,
    )
    + "\n"
)
print(P / f"{STEM}.pdf")

reference = pd.read_csv(
    TABLES / "reference_points.tsv", sep="\t", float_precision="round_trip"
)
actual = pd.read_csv(TABLES / "points.tsv", sep="\t", float_precision="round_trip")
pd.testing.assert_frame_equal(
    actual, reference, check_exact=False, rtol=1e-12, atol=1e-12
)
