"""Rebuild editable vector DRD2 heatmap using only SuppFig6-local tables."""

from pathlib import Path
import json, subprocess, hashlib
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches

plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "font.family": "DejaVu Sans",
    }
)
ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "tables/drd2_rna_atac_vector"
OUT = ROOT / "plots/regenerated"
gene = "DRD2"
cts = ["Astrocyte", "Neuron", "Oligodendrocyte lineage", "Microglia"]
mapping = json.loads((T / "katherine_region_mapping.json").read_text())
names = mapping["li_et_al"]["group_order"]
rna_structures = mapping["siletti_et_al"]["group_order"]
ev = pd.read_csv(T / "DRD2_linked_emvars.tsv", sep="\t")
ids = ev.eid.tolist()
assert len(ids) == 10
tags = {"ABC": "ABC", "MetaBrain": "MB", "meta-sc eQTL": "sc"}
labels = [
    f"{e.eid}\n{e.EmVar.replace(' emVar','')} | {'+'.join(tags[t] for t in e.mapping_sources.split(';'))}"
    for e in ev.itertuples()
]
matrices = {}
for ct in cts:
    slug = ct.lower().replace(" ", "_")
    mats = [
        pd.read_csv(T / f"DRD2_{slug}_{tag}.tsv", sep="\t", index_col=0)
        for tag in ["RNA_mean_log2CPM", "ATAC_mean_log2_signal", "RNA_z", "ATAC_z"]
    ]
    assert (
        mats[0].shape == (1, 10)
        and mats[1].shape == (10, 8)
        and list(mats[1].index) == ids
    )
    for signal, z in [(mats[0], mats[2]), (mats[1], mats[3])]:
        v = signal.where(signal.gt(0))
        sd = v.std(1)
        expected = v.sub(v.mean(1), axis=0).div(sd.where(sd.gt(0)), axis=0)
        np.testing.assert_allclose(z, expected, atol=1e-12, equal_nan=True)
    matrices[ct] = mats


def draw(mode):
    h = max(8, 3 + len(ids) * 0.48)
    fig, axs = plt.subplots(
        2,
        4,
        figsize=(23, h + 2),
        gridspec_kw={"height_ratios": [1, len(ids)], "hspace": 0.85, "wspace": 0.18},
        squeeze=False,
    )
    fig.subplots_adjust(left=0.21, right=0.92, bottom=0.24, top=0.88)
    if mode == "z":
        lim = max(
            np.nanmax(np.abs(v[k].to_numpy()))
            for v in matrices.values()
            for k in [2, 3]
        )
        lo, hi = -lim, lim
        cmap = "RdYlBu_r"
    for j, ct in enumerate(cts):
        r, atac, rz, az = matrices[ct]
        for row, m in enumerate((rz, az) if mode == "z" else (r, atac)):
            ax = axs[row, j]
            if mode != "z":
                lo = 0
                hi = max(v[row].values.max() for v in matrices.values())
                cmap = "YlOrRd"
            signal = (r, atac)[row]
            white_mask = (
                signal.isna().to_numpy()
                | signal.eq(0).to_numpy()
                | ~np.isfinite(m.to_numpy())
            )
            shown = np.ma.array(m.to_numpy(), mask=white_mask)
            palette = plt.get_cmap(cmap).copy()
            palette.set_bad("#BDBDBD")
            norm = matplotlib.colors.Normalize(vmin=lo, vmax=hi)
            im = matplotlib.cm.ScalarMappable(norm=norm, cmap=palette)
            for rr in range(m.shape[0]):
                for cc in range(m.shape[1]):
                    value = m.iat[rr, cc]
                    sv = signal.iat[rr, cc]
                    color = (
                        "white"
                        if sv == 0
                        else (
                            "#BDBDBD"
                            if not np.isfinite(value) or not np.isfinite(sv)
                            else palette(norm(value))
                        )
                    )
                    ax.add_patch(
                        matplotlib.patches.Rectangle(
                            (cc - 0.5, rr - 0.5),
                            1,
                            1,
                            facecolor=color,
                            edgecolor="none",
                            linewidth=0,
                            antialiased=False,
                            rasterized=False,
                        )
                    )
            ax.set_xlim(-0.5, m.shape[1] - 0.5)
            ax.set_ylim(m.shape[0] - 0.5, -0.5)
            ax.set_aspect("auto")
            ax.set_xticks(range(len(m.columns)))
            ax.set_xticklabels(
                rna_structures if row == 0 else names,
                rotation=55,
                ha="right",
                fontsize=8,
            )
            ax.set_yticks(range(len(m)))
            ax.set_yticklabels(
                ([gene + " RNA"] if row == 0 else labels) if j == 0 else [], fontsize=8
            )
            ax.tick_params(length=0)
            if row == 0:
                ax.set_title(ct, fontsize=12, pad=12)
            if j == 3:
                pos = ax.get_position()
                ca = fig.add_axes([0.935, pos.y0, 0.012, pos.height])
                cb = fig.colorbar(im, cax=ca)
                cb.solids.set_rasterized(False)
                cb.solids.set_edgecolor("face")
                cb.set_label(
                    (
                        "Within-cell-type Z"
                        if mode == "z"
                        else (
                            "Mean donor log2(1+CPM)"
                            if row == 0
                            else "Mean donor log2(1+overlap bp / million fragments)"
                        )
                    ),
                    fontsize=9,
                )
    fig.suptitle(
        f"{gene} expression and {len(ids)} linked emVars | Siletti RNA + Li ATAC\n"
        + (
            "Z across POSITIVE-signal structures only, within each feature and cell type"
            if mode == "z"
            else "Donor-averaged log-normalized signal; separate RNA and ATAC scales"
        ),
        fontsize=15,
        y=0.975,
    )
    fig.text(
        0.21,
        0.025,
        "White = zero signal; gray = missing or undefined Z. Z mean/SD exclude zeros. Dataset-specific group axes; emVars in hg19 coordinate order (IDs); ATAC quantified in hg38 +/-250 bp.\nRNA: pooled raw counts / all-feature library total. ATAC: pooled overlap bp / nuclear fragments. Both: per million, log2(1+x), equal donor mean.\n>=20 cells per donor group; >=2 donors per structure. All linked emVars retained, including zero rows. Sources: ABC; MB = MetaBrain; sc = meta-sc eQTL. Separate atlas donors, not paired multiome. RNA: 10 groups; ATAC: 8 groups; axes are not one-to-one.",
        fontsize=9,
        va="bottom",
    )
    return fig


fig = draw("z")
stem = OUT / "DRD2_siletti_li_brain_structures_RNA_ATAC_nonzero_only"
assert sum(len(ax.patches) for ax in fig.axes) == 360
fig.savefig(str(stem) + ".pdf")
plt.close(fig)
images = subprocess.check_output(["pdfimages", "-list", str(stem) + ".pdf"], text=True)
assert len(images.splitlines()) == 2, images
fonts = subprocess.check_output(["pdffonts", str(stem) + ".pdf"], text=True)
assert "Type 3" not in fonts
subprocess.run(
    ["pdftoppm", "-png", "-singlefile", "-r", "300", str(stem) + ".pdf", str(stem)],
    check=True,
)
(T / "validation.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "heatmap_vector_rectangles": 360,
            "pdf_raster_images": 0,
            "pdf_fonttype": 42,
            "zero_color": "white",
            "undefined_color": "#BDBDBD",
            "source_values_unchanged": True,
            "local_only_inputs": True,
            "pdf_sha256": hashlib.sha256(
                Path(str(stem) + ".pdf").read_bytes()
            ).hexdigest(),
        },
        indent=2,
    )
)
print("VECTOR_PDF_PASS")
