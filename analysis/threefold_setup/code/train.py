import os

N = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
for key in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = str(N)
from pathlib import Path
import json, argparse, time, hashlib
import pandas as pd, numpy as np, joblib
from scipy.stats import mannwhitneyu
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score, log_loss

R = Path(__file__).resolve().parents[1]
SRC = R
args = argparse.ArgumentParser()
args.add_argument("--fold", type=int, required=True)
F = args.parse_args().fold
D = R / "models" / f"outer{F}"
D.mkdir(parents=True, exist_ok=True)
read = lambda p: pd.read_csv(p, sep="\t")
m = read(R / "inputs/allele_metadata.tsv")
v = read(R / "inputs/variant_data.tsv.gz").set_index("variant_id")
role = f"outer{F}_role"
A = np.load(SRC / "inputs/ag_embeddings.npy", mmap_mode="r")
K = np.load(SRC / "inputs/kmer_features.npy", mmap_mode="r")
Y = m.logRD.to_numpy()
idx = {r: np.flatnonzero(m[role].eq(r)) for r in ["train", "validation", "test"]}
for r in ["validation", "test"]:
    assert not set(m.iloc[idx["train"]].chromosome) & set(m.iloc[idx[r]].chromosome)
assert not set(m.iloc[idx["validation"]].chromosome) & set(
    m.iloc[idx["test"]].chromosome
)
# Independently audit exact/RC sequence overlap across roles, without changing supplied splits.
trans = str.maketrans("ACGT", "TGCA")
canonical = m.sequence_150bp.map(lambda s: min(s, s.translate(trans)[::-1]))
overlap = (
    pd.DataFrame({"seq": canonical, "role": m[role]}).groupby("seq").role.nunique()
)
assert overlap.max() == 1
(v[[role, "chromosome"]]).to_csv(D / "split_membership.tsv", sep="\t")
seed = 20261028 + F


def reg(name):
    if name == "AG_RF":
        return RandomForestRegressor(
            n_estimators=300,
            max_features="sqrt",
            min_samples_leaf=5,
            n_jobs=N,
            random_state=seed,
        )
    return make_pipeline(StandardScaler(), Ridge(alpha=1000, solver="cholesky"))


def paired(z):
    s = m[["variant_id", "mpra_allele"]].copy()
    s["p"] = z
    a = s[s.mpra_allele.eq("A1")].set_index("variant_id").p.reindex(v.index)
    b = s[s.mpra_allele.eq("A2")].set_index("variant_id").p.reindex(v.index)
    return np.column_stack(
        [(a + b) / 2, abs(a - b), np.minimum(a, b), np.maximum(a, b)]
    )


base = {}
regpred = m[["element_id", "variant_id", "mpra_allele", role, "logRD"]].copy()
for name, X in [("AG_Ridge", A), ("AG_RF", A), ("Kmer_Ridge", K)]:
    path = D / f"{name}_predictions.npz"
    if path.exists():
        cached = np.load(path)
        pred = cached["pred"]
        inner = cached["inner"]
    else:
        print("REG start", F, name, flush=True)
        model = reg(name)
        tr = idx["train"]
        model.fit(np.asarray(X[tr], dtype=float), Y[tr])
        pred = np.full(len(m), np.nan)
        for r in ["validation", "test"]:
            pred[idx[r]] = model.predict(np.asarray(X[idx[r]], dtype=float))
        joblib.dump(
            {
                "model": model,
                "train_ids": m.iloc[tr].variant_id.unique().tolist(),
                "validation_ids": m.iloc[idx["validation"]]
                .variant_id.unique()
                .tolist(),
                "test_ids": m.iloc[idx["test"]].variant_id.unique().tolist(),
            },
            D / (name + ".joblib"),
            compress=3,
        )
        inner = np.full(len(m), np.nan)
        if name == "AG_Ridge":
            audits = []
            for j, (it, iv) in enumerate(
                GroupKFold(3).split(tr, groups=m.iloc[tr].chromosome)
            ):
                ti, vi = tr[it], tr[iv]
                m1 = reg(name)
                m1.fit(np.asarray(X[ti], dtype=float), Y[ti])
                inner[vi] = m1.predict(np.asarray(X[vi], dtype=float))
                audits.append(
                    {
                        "inner_fold": j,
                        "train_chromosomes": sorted(m.iloc[ti].chromosome.unique()),
                        "heldout_chromosomes": sorted(m.iloc[vi].chromosome.unique()),
                    }
                )
                print("INNER", F, j, flush=True)
            (D / "inner_split_audit.json").write_text(json.dumps(audits, indent=2))
        np.savez_compressed(path, pred=pred, inner=inner)
    regpred[name] = pred
    if name == "AG_Ridge":
        combined = pred.copy()
        combined[idx["train"]] = inner[idx["train"]]
        base["AG Ridge"] = paired(combined)
        assert np.isfinite(base["AG Ridge"]).all()
    print("REG ready", F, name, flush=True)
regpred[regpred[role].isin(["validation", "test"])].to_csv(
    R / "tables" / f"outer{F}_allele_predictions.tsv.gz", sep="\t", index=False
)
# Paired embeddings: mean + absolute difference (swap invariant).
ai = (
    m[m.mpra_allele.eq("A1")]
    .reset_index()
    .set_index("variant_id")
    .loc[v.index, "index"]
    .to_numpy()
)
bi = (
    m[m.mpra_allele.eq("A2")]
    .reset_index()
    .set_index("variant_id")
    .loc[v.index, "index"]
    .to_numpy()
)
base["AG embedding"] = np.concatenate(
    [(A[ai] + A[bi]) / 2, np.abs(A[ai] - A[bi])], axis=1
)
x = pd.read_pickle(R / "inputs/track_features.pkl").reindex(v.index)
base["AG tracks"] = x.to_numpy(float)
for cell in ["HepG2", "K562", "WTC11"]:
    a = v[f"LegNet_{cell}_A1"].to_numpy()
    b = v[f"LegNet_{cell}_A2"].to_numpy()
    base[f"LegNet {cell}"] = np.column_stack([a, b, abs(a - b), (a + b) / 2])
cbcols = [c for c in v if c.startswith("ChromBPNet_") and c != "ChromBPNet_fixed"]
assert len(cbcols) == 46
z = v[cbcols].to_numpy()
base["ChromBPNet"] = np.concatenate([z, np.abs(z)], axis=1)
labels = v.EmVar
known = (
    labels.isin(["Enhancing emVar", "Non-emVar", "Silencing emVar"])
    & v.common_available
)
sig = v.common_available & v.FDR_allelic.notna()
outputs = []
validations = []


def clf(head, trees=300):
    if head == "RF":
        return RandomForestClassifier(
            n_estimators=trees,
            max_features="sqrt",
            min_samples_leaf=5 if trees == 200 else 10,
            class_weight="balanced",
            n_jobs=N,
            random_state=seed,
        )
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(C=1, class_weight="balanced", solver="lbfgs", max_iter=3000),
    )


def emit(task, family, head, ids, truth, p, classes):
    for label in classes:
        outputs.append(
            pd.DataFrame(
                {
                    "variant_id": v.index[ids],
                    "outer_fold": F,
                    "task": task,
                    "model": family + " → " + head,
                    "class": str(label),
                    "truth": truth,
                    "score": p[:, list(classes).index(label)],
                }
            )
        )


def fit_task(family, head, task, mask, y):
    ids = {
        r: np.flatnonzero(mask & v[role].eq(r)) for r in ["train", "validation", "test"]
    }
    tr, va, te = [ids[r] for r in ["train", "validation", "test"]]
    X = base[family]
    imputer = SimpleImputer(strategy="median")
    xt = imputer.fit_transform(X[tr])
    xv = imputer.transform(X[va])
    xe = imputer.transform(X[te])
    model = clf(head, 200 if family == "AG tracks" and task == "binary" else 300)
    model.fit(xt, y[tr])
    p = model.predict_proba(xe)
    pv = model.predict_proba(xv)
    emit(task, family, head, te, y[te], p, model.classes_)
    validations.append(
        {
            "task": task,
            "model": family + " → " + head,
            "outer_fold": F,
            "train_n": len(tr),
            "validation_n": len(va),
            "test_n": len(te),
            "validation_logloss": log_loss(y[va], pv, labels=model.classes_),
        }
    )
    joblib.dump(
        {
            "model": model,
            "imputer": imputer,
            "train_ids": v.index[tr].tolist(),
            "validation_ids": v.index[va].tolist(),
            "test_ids": v.index[te].tolist(),
            "classes": model.classes_,
        },
        D / (family.replace(" ", "_") + "_" + head + "_" + task + ".joblib"),
        compress=3,
    )
    print("CLASS ready", F, family, head, task, flush=True)


for family, heads in [
    ("AG Ridge", ["Logistic", "RF"]),
    ("AG embedding", ["RF"]),
    ("LegNet HepG2", ["Logistic"]),
    ("LegNet K562", ["Logistic"]),
    ("LegNet WTC11", ["Logistic"]),
]:
    for head in heads:
        fit_task(family, head, "binary", known, labels.ne("Non-emVar").to_numpy(int))
        fit_task(family, head, "three_class", known, labels.to_numpy())
for family, heads in [
    ("AG Ridge", ["Logistic", "RF"]),
    ("AG embedding", ["RF"]),
    ("ChromBPNet", ["Logistic", "RF"]),
    ("LegNet HepG2", ["Logistic", "RF"]),
    ("LegNet K562", ["Logistic", "RF"]),
    ("LegNet WTC11", ["Logistic", "RF"]),
]:
    for head in heads:
        fit_task(family, head, "sig_allelic", sig, v.FDR_allelic.lt(0.05).to_numpy(int))
fit_task("AG tracks", "RF", "binary", known, labels.ne("Non-emVar").to_numpy(int))
# Original aggregate-PCA binary model, training-only top-five selection.
y = labels.ne("Non-emVar").to_numpy(int)
tr = np.flatnonzero(known & v[role].eq("train"))
va = np.flatnonzero(known & v[role].eq("validation"))
te = np.flatnonzero(known & v[role].eq("test"))
imp = SimpleImputer(strategy="median")
xx = imp.fit_transform(base["AG tracks"][tr])
vv = imp.transform(base["AG tracks"][va])
ee = imp.transform(base["AG tracks"][te])
ai = np.flatnonzero(x.columns.str.startswith("active.quantile_score"))
di = np.flatnonzero(x.columns.str.startswith("differential.quantile_score"))
u, p = mannwhitneyu(
    xx[y[tr] == 0][:, ai],
    xx[y[tr] == 1][:, ai],
    axis=0,
    method="asymptotic",
    use_continuity=False,
)
eff = abs(2 * u / ((y[tr] == 0).sum() * (y[tr] == 1).sum()) - 1)
order = np.argsort(p)
q = np.empty(len(p))
q[order] = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[
    ::-1
]
top = ai[np.lexsort((q, -eff, -(q < 0.05).astype(int)))[:5]]


def agg(a):
    t = a[:, top].mean(1)
    mean = a[:, ai].mean(1)
    return np.column_stack([t, mean, a[:, di].mean(1), t - mean])


model = make_pipeline(
    StandardScaler(),
    PCA(3, random_state=seed),
    LogisticRegression(C=1, class_weight="balanced", max_iter=3000),
)
model.fit(agg(xx), y[tr])
emit(
    "binary",
    "AG tracks",
    "PCA/Logistic",
    te,
    y[te],
    model.predict_proba(agg(ee)),
    model.classes_,
)
joblib.dump(
    {
        "model": model,
        "imputer": imp,
        "top": top,
        "active": ai,
        "differential": di,
        "features": x.columns.tolist(),
        "train_ids": v.index[tr].tolist(),
        "validation_ids": v.index[va].tolist(),
        "test_ids": v.index[te].tolist(),
    },
    D / "tracks_aggregate.joblib",
    compress=3,
)
# Dedicated pairwise RF and L1 logistic; choose C using supplied validation only.
for name, pos, neg in [
    ("Enhancing vs Non-emVar", "Enhancing emVar", "Non-emVar"),
    ("Silencing vs Non-emVar", "Silencing emVar", "Non-emVar"),
    ("Enhancing vs Silencing", "Enhancing emVar", "Silencing emVar"),
]:
    mask = known & labels.isin([pos, neg])
    y = labels.eq(pos).to_numpy(int)
    tr = np.flatnonzero(mask & v[role].eq("train"))
    va = np.flatnonzero(mask & v[role].eq("validation"))
    te = np.flatnonzero(mask & v[role].eq("test"))
    imp = SimpleImputer(strategy="median")
    xt = imp.fit_transform(base["AG tracks"][tr])
    xv = imp.transform(base["AG tracks"][va])
    xe = imp.transform(base["AG tracks"][te])
    rf = RandomForestClassifier(
        n_estimators=300,
        max_features="sqrt",
        min_samples_leaf=5,
        class_weight="balanced",
        n_jobs=N,
        random_state=seed,
    )
    rf.fit(xt, y[tr])
    emit(name, "AG tracks", "RF", te, y[te], rf.predict_proba(xe), rf.classes_)
    best = None
    trace = []
    for C in np.logspace(-4, 2, 19):
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(
                C=C,
                penalty="l1",
                solver="liblinear",
                tol=1e-6,
                max_iter=20000,
                intercept_scaling=100,
            ),
        )
        model.fit(xt, y[tr])
        loss = log_loss(y[va], model.predict_proba(xv))
        trace.append({"C": float(C), "validation_logloss": loss})
        if best is None or loss < best[0]:
            best = (loss, model, C)
    model = best[1]
    emit(name, "AG tracks", "LASSO", te, y[te], model.predict_proba(xe), model.classes_)
    joblib.dump(
        {
            "RF": rf,
            "LASSO": model,
            "imputer": imp,
            "selected_C": best[2],
            "validation_trace": trace,
            "train_ids": v.index[tr].tolist(),
            "validation_ids": v.index[va].tolist(),
            "test_ids": v.index[te].tolist(),
        },
        D / ("tracks_" + name.replace(" ", "_") + ".joblib"),
        compress=3,
    )
    print("PAIR ready", F, name, flush=True)
pd.concat(outputs, ignore_index=True).to_csv(
    R / "tables" / f"outer{F}_classifier_predictions.tsv.gz", sep="\t", index=False
)
pd.DataFrame(validations).to_csv(
    R / "tables" / f"outer{F}_validation_metrics.tsv", sep="\t", index=False
)
(D / "COMPLETE.json").write_text(
    json.dumps(
        {
            "status": "PASS",
            "outer_fold": F,
            "train_variants": int(v[role].eq("train").sum()),
            "validation_variants": int(v[role].eq("validation").sum()),
            "test_variants": int(v[role].eq("test").sum()),
            "test_excluded_from_fit_and_selection": True,
            "validation_excluded_from_fit": True,
            "exact_reverse_complement_sequence_overlap": 0,
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        },
        indent=2,
    )
)
print("COMPLETE", F, flush=True)
