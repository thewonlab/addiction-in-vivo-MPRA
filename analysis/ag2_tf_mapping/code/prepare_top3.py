"""Prepare the frontal cortex TF universe and top three hits per variant."""

from pathlib import Path
import pandas as pd
import numpy as np

O = D = Path(__file__).resolve().parents[1]
B = O / "inputs"
(O / "tables").mkdir(exist_ok=True)
a = pd.read_csv(D / "inputs/variant_annotations.tsv", sep="\t")
a = a[a.EmVar.isin(["Enhancing emVar", "Silencing emVar"])]
cat = pd.read_csv(D / "inputs/UBERON_0001870_catalog.tsv", sep="\t")
cat = cat[
    cat.output_type.eq("CHIP_TF") & cat.variant_scorer.str.contains("DIFF_LOG2_SUM")
]
mat = pd.read_parquet(D / "inputs/frontal_TF_scores_A2_minus_A1.parquet")
mot = pd.read_csv(
    B / "motifbreakR_strong_variant_TF_pairs.tsv", sep="\t"
).drop_duplicates()
mot = mot[mot.eid.isin(a.eid)]
z = (
    mat.rename_axis("eid")
    .reset_index()
    .melt(id_vars="eid", var_name="feature", value_name="score")
    .merge(cat[["feature", "transcription_factor", "track_name"]], on="feature")
    .rename(columns={"transcription_factor": "target"})
)
z = z[np.isfinite(z.score)]
z["abs_score"] = z.score.abs()
z = z.sort_values(["abs_score", "feature"], ascending=[False, True]).drop_duplicates(
    ["eid", "target"]
)
z["motif_hit"] = pd.MultiIndex.from_frame(z[["eid", "target"]]).isin(
    pd.MultiIndex.from_frame(mot)
)
z = z.merge(a[["eid", "EmVar", "LOC"]], on="eid", validate="many_to_one")
z["rank"] = np.nan
nonzero = z.abs_score.gt(0)
rank = z[nonzero].sort_values(
    ["eid", "abs_score", "target"], ascending=[True, False, True]
)
z.loc[rank.index, "rank"] = rank.groupby("eid").cumcount() + 1
z.to_parquet(O / "tables/all_variant_TF_candidates.parquet", index=False)
targets = pd.DataFrame({"target": sorted(z.target.unique())})
targets.to_csv(O / "tables/TF_nonemvar_background.tsv", sep="\t", index=False)
for group in ["Enhancing", "Silencing"]:
    hits = z[z.EmVar.eq(group + " emVar") & z["rank"].le(3)]
    hits.to_csv(O / "tables" / f"selected_{group}_top3.tsv.gz", sep="\t", index=False)
