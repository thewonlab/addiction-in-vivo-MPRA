from pathlib import Path
import pandas as pd, numpy as np, json, hashlib

R = Path(__file__).resolve().parents[1]
cfg = json.loads((R / "config.json").read_text())
source = Path(cfg["source_root"])
cb = Path(cfg["chrombpnet_root"])
v = pd.read_csv(source / "inputs/variant_data.tsv.gz", sep="\t").set_index("variant_id")
manifest = pd.read_csv(cb / "summary_manifest.tsv", sep="\t")
assert len(manifest) == 46
signed = [c for c in v if c.startswith("ChromBPNet_") and c != "ChromBPNet_fixed"]
assert len(signed) == 46
means = {}
audit = []
for z in manifest.itertuples():
    p = cb / "summary" / z.stage / z.cluster / "mpra_annotated_scores.tsv.gz"
    d = pd.read_csv(
        p,
        sep="\t",
        usecols=[
            "eid",
            "predicted_A1_counts",
            "predicted_A2_counts",
            "logfc.mpra_A2_vs_A1",
        ],
    ).set_index("eid")
    assert d.index.is_unique
    d = d.reindex(v.index)
    a = d.predicted_A1_counts.to_numpy()
    b = d.predicted_A2_counts.to_numpy()
    finite = np.isfinite(a) & np.isfinite(b)
    assert (a[finite] >= 0).all() and (b[finite] >= 0).all()
    c = f"ChromBPNet_{z.stage}_{z.cluster}"
    assert c in signed
    assert np.allclose(v[c], -d["logfc.mpra_A2_vs_A1"], equal_nan=True)
    means[c + "_mean_log1p_counts"] = (np.log1p(a) + np.log1p(b)) / 2
    audit.append(
        dict(
            condition=c,
            path=str(p),
            sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
            finite=int(finite.sum()),
            n=len(v),
        )
    )
x = pd.DataFrame(index=v.index)
for c in signed:
    x[c] = v[c]
for c in signed:
    x["abs(" + c + ")"] = v[c].abs()
for c in signed:
    x[c + "_mean_log1p_counts"] = means[c + "_mean_log1p_counts"]
assert x.shape[1] == 138
assert np.isfinite(x.loc[v.common_available]).all().all()
x.to_csv(R / "inputs/chrombpnet_features.tsv.gz", sep="\t")
v.to_csv(R / "inputs/variant_data.tsv.gz", sep="\t")
(R / "provenance/feature_audit.json").write_text(
    json.dumps(
        dict(
            status="PASS",
            definition="For each of 46 conditions: original signed A1-minus-A2 logFC, its absolute value, and mean(log1p(predicted_A1_counts), log1p(predicted_A2_counts)). Natural logarithm for added mean; original differential untouched.",
            features=138,
            conditions=audit,
            common_cohort=int(v.common_available.sum()),
        ),
        indent=2,
    )
)
print("PASS features", x.shape, flush=True)
