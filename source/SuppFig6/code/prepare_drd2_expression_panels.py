"""Extract the DRD2 RNA/ATAC page and plot neuronal DRD2 in section 426."""

from pathlib import Path
import hashlib
import json
import subprocess
import tempfile
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
EXPLORE = (
    BASE.parents[1]
    / "Results/pooling_scheme_3/Gene_Biology_analysis/Gene_vs_Pleiotropic/explore"
)
OUT = BASE / "plots/regenerated"
AUDIT = BASE / "tables/drd2_section_426_neurons"
AUDIT.mkdir(exist_ok=True)
# Rebuild from local tables; do not restore the old raster PDF extraction.
import sys

if "--spatial-only" not in sys.argv:
    subprocess.run(
        [sys.executable, str(BASE / "code/plot_drd2_rna_atac_vector.py")], check=True
    )
pdf = OUT / "DRD2_siletti_li_brain_structures_RNA_ATAC_nonzero_only.pdf"

cache = AUDIT / "section_426_drd2_input.npz"
with np.load(cache) as data:
    xy = data["xy"].astype(float)
    labels = data["labels"].astype(str)
    expression = data["expression_log1p"].astype(float)
normalization = pd.read_csv(AUDIT / "drd2_atlas_normalization.tsv", sep="\t").iloc[0]
mu = float(normalization["atlas_mean_log1p"])
sd = float(normalization["atlas_sd_log1p"])
assert sd > 0
z = (expression - mu) / sd
assert np.isfinite(z).all()
keep = (
    np.char.endswith(labels, " Glut")
    | np.char.endswith(labels, " GABA")
    | np.isin(labels, ["21 MB Dopa", "22 MB-HB Sero"])
)
class_number = np.array([int(label.split()[0]) for label in labels])
np.testing.assert_array_equal(keep, class_number <= 29)
assert (
    np.isfinite(xy).all() and np.isfinite(expression).all() and (expression >= 0).all()
)
counts = pd.Series(labels[keep]).value_counts().sort_index()
assert counts["21 MB Dopa"] == 121 and counts["22 MB-HB Sero"] == 26
record = json.loads((AUDIT / "orientation.json").read_text())
assert "sagittal" in str(record["orientation"]).lower()
transform = np.array(record["matrix"])
np.testing.assert_allclose(transform.T @ transform, np.eye(2), atol=1e-8)
xy = (xy - xy.mean(0)) @ transform
# Retain the original slice extent while displaying only neuronal cells.
lo, hi = xy.min(0), xy.max(0)
pad = np.maximum((hi - lo) * 0.04, 1)
indices = np.flatnonzero(keep)
indices = indices[np.argsort(z[indices], kind="stable")]
limit = float(np.max(np.abs(z[keep])))
assert limit > 0
plt.rcParams.update({"font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(9, 8))
fig.subplots_adjust(left=0.025, right=0.86, bottom=0.12, top=0.90)
points = ax.scatter(
    xy[indices, 0],
    xy[indices, 1],
    c=z[indices],
    s=1.8,
    cmap="RdBu_r",
    vmin=-limit,
    vmax=limit,
    linewidths=0,
)
ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0])
ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
ax.set_aspect("equal")
ax.axis("off")
fig.suptitle(
    "DRD2 expression Z-score | Sagittal section 426 | Neurons", fontsize=15, y=0.96
)
cb = fig.colorbar(points, cax=fig.add_axes([0.88, 0.28, 0.022, 0.43]))
cb.set_label("DRD2 Z-score (atlas-wide reference)", fontsize=10)
fig.text(
    0.045,
    0.045,
    f"{keep.sum():,} neurons, including MB Dopa (121) and MB-HB Sero (26)\n"
    "Atlas-wide Z(log1p imputed expression); original section orientation.",
    fontsize=9,
)
png = OUT / "st_section_426_DRD2_expression_neurons_including_MB_Dopa_MB_HB_Sero.png"
fig.savefig(png, dpi=300, facecolor="white")
plt.close(fig)
np.savez_compressed(
    AUDIT / "section_426_drd2_zscore_plotted.npz",
    xy=xy[indices],
    z=z[indices],
    expression_log1p=expression[indices],
    labels=labels[indices],
)
counts.rename_axis("cell_type").rename("cells").to_csv(
    AUDIT / "included_cell_type_counts.tsv", sep="\t"
)
(AUDIT / "validation.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "section": 426,
            "gene": "DRD2",
            "source_cache": str(cache),
            "total_cells": len(labels),
            "neurons_plotted": int(keep.sum()),
            "non_neurons_excluded": int((~keep).sum()),
            "MB_Dopa": 121,
            "MB_HB_Sero": 26,
            "expression": "Atlas-wide cell-weighted population Z-score of log1p FuseMap-imputed DRD2 expression",
            "atlas_mean_log1p": mu,
            "atlas_sd_log1p": sd,
            "z_range_neurons": [float(z[keep].min()), float(z[keep].max())],
            "color_range": [-limit, limit],
            "color_limit_method": "Symmetric maximum absolute neuronal Z in this section; no clipping",
            "orientation": str(record["orientation"]),
            "colormap": "RdBu_r",
            "color_direction": "low blue, high red",
            "dpi": 300,
            "png": str(png),
            "rna_atac_renderer": "code/plot_drd2_rna_atac_vector.py",
            "rna_atac_pdf_sha256": hashlib.sha256(pdf.read_bytes()).hexdigest(),
            "vector_pdf": str(pdf),
            "local_table_rebuild": True,
        },
        indent=2,
    )
    + "\n"
)
print(
    f"PASS: DRD2 PDF/PNG and spatial PNG; {keep.sum():,} neurons / {len(labels):,} cells."
)
print(png)
