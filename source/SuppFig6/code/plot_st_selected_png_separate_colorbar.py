from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.colorbar import ColorbarBase
from matplotlib.patches import Patch

BASE = Path(__file__).resolve().parents[1]
SRC = BASE / "tables/st_selected_pleiotropic_no_vascular"
OUT = BASE / "plots/regenerated"
meta = json.loads((SRC / "validation.json").read_text())
limit = meta["color_limit"]
key = pd.read_csv(SRC / "annotation_color_key.tsv", sep="\t")
plt.rcParams.update(
    {"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "DejaVu Sans"}
)
allen = {120: 46, 179: 69, 198: 73, 251: 87}
data = {}
observed = {"cell_type": set(), "brain_region": set()}
for sections in meta["groups"].values():
    for s in sections:
        d = dict(np.load(SRC / f"section_{s:03d}_plot_data.npz"))
        data[s] = d
        for k in observed:
            observed[k].update(d[k].tolist())
colors = {
    k: dict(
        zip(
            key.loc[key.panel == panel, "label"],
            key.loc[key.panel == panel, "hex_color"],
        )
    )
    for k, panel in [("cell_type", 3), ("brain_region", 2)]
}
for k in observed:
    assert observed[k] <= colors[k].keys()
assert not any("vascular" in x.lower() for x in observed["cell_type"])
regions = dict(
    zip(
        key.loc[key.panel == 2, "label"],
        key.loc[key.panel == 2, "region_number"].astype(int),
    )
)


def row(axes, s):
    d = data[s]
    xy = d["xy"]
    score = d["score"]
    order = np.argsort(score)
    size = 1.3 if len(score) > 50000 else 2.0
    lo = xy.min(0)
    hi = xy.max(0)
    pad = np.maximum((hi - lo) * 0.04, 1)
    for ax in axes:
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
        ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    axes[0].scatter(
        xy[order, 0],
        xy[order, 1],
        c=score[order],
        s=size,
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
        linewidths=0,
    )
    for ax, k in zip(axes[1:], ["cell_type", "brain_region"]):
        ax.scatter(
            xy[:, 0], xy[:, 1], c=[colors[k][x] for x in d[k]], s=size, linewidths=0
        )
    for label in np.unique(d["brain_region"]):
        mask = d["brain_region"] == label
        if mask.sum() >= max(50, 0.005 * len(mask)):
            x, y = np.median(xy[mask], axis=0)
            axes[2].text(
                x,
                y,
                str(regions[label]),
                ha="center",
                va="center",
                fontsize=7,
                bbox=dict(boxstyle="round,pad=.1", fc="white", ec="none", alpha=0.8),
            )
    title = f"Section {s:03d}" + (f" | Allen {allen[s]}" if s in allen else "")
    for ax, label in zip(
        axes, ["Pleiotropic gene-set expression", "Cell type", "Brain region"]
    ):
        ax.set_title(title + "\n" + label, fontsize=12)
    axes[0].text(
        0.5,
        -0.025,
        f"{len(score):,} non-vascular cells",
        transform=axes[0].transAxes,
        ha="center",
        fontsize=9,
    )


def save(sections, path, title):
    fig, axes = plt.subplots(
        len(sections), 3, figsize=(24, 7.5 * len(sections)), squeeze=False
    )
    for aa, s in zip(axes, sections):
        row(aa, s)
    fig.subplots_adjust(
        left=0.015,
        right=0.985,
        bottom=0.07 / len(sections),
        top=1 - 0.16 / len(sections),
        wspace=0.04,
        hspace=0.16,
    )
    fig.suptitle(title, fontsize=18, y=1 - 0.025 / len(sections))
    fig.text(
        0.03,
        0.012 / len(sections),
        "All cell types except vascular (immune included). Original orientation and atlas-wide mean of 159 gene Z-scores retained. Legends supplied separately.",
        fontsize=10,
    )
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)


for group, sections in meta["groups"].items():
    for s in sections:
        save(
            [s],
            OUT / f"st_{group}_section_{s:03d}_pleiotropic_no_vascular.png",
            f"Section {s:03d} | Pleiotropic spatial maps",
        )
    save(
        sections,
        OUT / f"st_{group}_pleiotropic_no_vascular_combined.png",
        group.replace("_", " ").title() + " | Pleiotropic spatial maps",
    )
    print(group, "complete", flush=True)
fig = plt.figure(figsize=(15, 10))
cax = fig.add_axes([0.045, 0.24, 0.025, 0.6])
cb = ColorbarBase(
    cax,
    cmap=plt.get_cmap("RdBu_r"),
    norm=Normalize(-limit, limit),
    orientation="vertical",
    extend="both",
)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
cb.set_label("Mean gene Z-score (atlas-wide reference)")
fig.text(0.035, 0.9, "Pleiotropic gene score", fontsize=13, weight="bold")
for k, rect, title, ncol in [
    ("cell_type", [0.17, 0.1, 0.53, 0.79], "Cell type", 2),
    ("brain_region", [0.72, 0.1, 0.27, 0.79], "Brain region", 1),
]:
    ax = fig.add_axes(rect)
    ax.axis("off")
    handles = [
        Patch(
            facecolor=color,
            edgecolor="none",
            label=(f"{regions[label]}. " + label if k == "brain_region" else label),
        )
        for label, color in colors[k].items()
        if label in observed[k]
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        frameon=False,
        ncol=ncol,
        fontsize=10,
        title=title,
        title_fontsize=13,
        labelspacing=1.05,
        columnspacing=1,
    )
fig.suptitle("Shared legends | Selected pleiotropic spatial maps", fontsize=17, y=0.97)
fig.text(
    0.035,
    0.045,
    "Colors follow the original atlas annotation key. Only categories present in the six selected non-vascular slices are shown.\nRegion numbers match the map labels. The same cells and coordinates are used in all three panels.",
    fontsize=10,
)
fig.savefig(OUT / "st_pleiotropic_no_vascular_shared_colorbar.pdf", facecolor="white")
plt.close(fig)
(SRC / "triptych_validation.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "groups": meta["groups"],
            "panels": ["gene score", "cell type", "brain region"],
            "cell_types": sorted(observed["cell_type"]),
            "brain_regions": sorted(observed["brain_region"]),
            "shared_color_limit": limit,
            "dpi": 300,
            "same_cells_in_all_panels": True,
        },
        indent=2,
    )
)
print("PASS: eight triptych PNGs and shared vector legends PDF", flush=True)
