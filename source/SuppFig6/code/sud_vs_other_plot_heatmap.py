import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42})


def save(fig, stem):
    for ext in ["png", "pdf"]:
        fig.savefig(
            OUT / f"{stem}.{ext}", dpi=180, bbox_inches="tight", facecolor="white"
        )
    plt.close(fig)


def stars(q):
    return "**" if q < 0.05 else "*" if q < 0.1 else ""


foot = "DEG: source FDR < 0.05; no effect-size cutoff; all signs pooled. One-sided Fisher enrichment.\n** q < 0.05; * 0.05 ≤ q < 0.10. BH across 30 tests (selected four-study exploratory family). Original 95-test q retained in tables.\nRexach: INS only, pooled LME proxy background. Bipolar: inferred input background."
lookup = r.set_index(["direction", "study", "disease", "target"])
fig, ax = plt.subplots(figsize=(10, 8))
axes = [ax]
vmax = max(2, float(-np.log10(r.p_enrichment.clip(lower=1e-300)).min()))
vmax = float((-np.log10(r.p_enrichment.clip(lower=1e-300))).max())
for ax, (direction, title) in zip(axes, directions.items()):
    rows = [[lookup.loc[(direction, *key, t)] for t in targets] for key in order]
    vals = np.array(
        [[-np.log10(max(row.p_enrichment, 1e-300)) for row in rr] for rr in rows]
    )
    im = ax.imshow(vals, cmap="Reds", vmin=0, vmax=vmax, aspect="auto")
    for i, rr in enumerate(rows):
        for j, row in enumerate(rr):
            ax.text(
                j,
                i,
                f"{int(row.intersection_n)}{stars(row.q_BH_selected_30)}",
                ha="center",
                va="center",
                color="white" if vals[i, j] > 0.65 * vmax else "black",
            )
    ax.set_yticks(
        range(6),
        [f"{label} (n={int(rr[0].reference_n):,})" for label, rr in zip(labels, rows)],
        fontsize=9,
    )
    ax.set_xticks(
        range(5),
        [f"{t}\n(n={len(tsets[t])})" for t in targets],
        rotation=45,
        ha="right",
    )
    ax.set_title(title)
fig.suptitle("Four studies · MPRA gene-set enrichment", fontsize=18)
fig.subplots_adjust(left=0.32, right=0.86, bottom=0.34, top=0.87)
fig.colorbar(
    im, cax=fig.add_axes([0.89, 0.35, 0.018, 0.50]), label="−log10(Fisher enrichment P)"
)
fig.text(
    0.02,
    0.02,
    "Cell numbers: overlapping genes. Row n: unique DEG genes.\n" + foot,
    fontsize=9,
)
save(fig, "heatmap_four_studies_all")
