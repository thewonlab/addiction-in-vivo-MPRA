from pathlib import Path
import os

N = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
for k in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[k] = str(N)
import pandas as pd, numpy as np, joblib, json
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import log_loss

R = Path(__file__).resolve().parents[1]
F = int(os.environ["SLURM_ARRAY_TASK_ID"])
D = R / "models" / f"outer{F}"
D.mkdir(parents=True, exist_ok=True)
v = pd.read_csv(R / "inputs/variant_data.tsv.gz", sep="\t").set_index("variant_id")
x = (
    pd.read_csv(R / "inputs/chrombpnet_features.tsv.gz", sep="\t")
    .set_index("variant_id")
    .loc[v.index]
)
assert x.shape[1] == 138
X = x.to_numpy()
role = f"outer{F}_role"
known = (
    v.EmVar.isin(["Enhancing emVar", "Silencing emVar", "Non-emVar"])
    & v.common_available
)
sig = v.common_available & v.FDR_allelic.notna()
seed = 20261028 + F
out = []
audit = []
for task, mask, y in [
    ("binary", known, v.EmVar.ne("Non-emVar").to_numpy(int)),
    ("three_class", known, v.EmVar.to_numpy()),
    ("sig_allelic", sig, v.FDR_allelic.lt(0.05).to_numpy(int)),
]:
    ids = {
        r: np.flatnonzero(mask & v[role].eq(r)) for r in ["train", "validation", "test"]
    }
    tr, va, te = [ids[r] for r in ["train", "validation", "test"]]
    for r1, r2 in [("train", "validation"), ("train", "test"), ("validation", "test")]:
        assert not set(v.iloc[ids[r1]].chromosome) & set(v.iloc[ids[r2]].chromosome)
    for head in ["Logistic", "RF"]:
        imp = SimpleImputer(strategy="median")
        xt = imp.fit_transform(X[tr])
        xv = imp.transform(X[va])
        xe = imp.transform(X[te])
        model = (
            make_pipeline(
                StandardScaler(),
                LogisticRegression(
                    C=1, class_weight="balanced", solver="lbfgs", max_iter=3000
                ),
            )
            if head == "Logistic"
            else RandomForestClassifier(
                n_estimators=300,
                max_features="sqrt",
                min_samples_leaf=10,
                class_weight="balanced",
                n_jobs=N,
                random_state=seed,
            )
        )
        model.fit(xt, y[tr])
        p = model.predict_proba(xe)
        pv = model.predict_proba(xv)
        assert np.isfinite(p).all() and np.allclose(p.sum(axis=1), 1)
        for j, label in enumerate(model.classes_):
            out.append(
                pd.DataFrame(
                    dict(
                        variant_id=v.index[te],
                        outer_fold=F,
                        task=task,
                        model="ChromBPNet → " + head,
                        **{"class": str(label)},
                        truth=y[te],
                        score=p[:, j],
                    )
                )
            )
        payload = dict(
            model=model,
            imputer=imp,
            train_ids=v.index[tr].tolist(),
            validation_ids=v.index[va].tolist(),
            test_ids=v.index[te].tolist(),
            classes=model.classes_,
            features=x.columns.tolist(),
        )
        fn = D / f"ChromBPNet_{head}_{task}.joblib"
        joblib.dump(payload, fn, compress=3)
        re = joblib.load(fn)
        assert np.allclose(
            re["model"].predict_proba(
                re["imputer"].transform(x.loc[re["test_ids"]].to_numpy())
            ),
            p,
        )
        audit.append(
            dict(
                task=task,
                head=head,
                outer_fold=F,
                n_train=len(tr),
                n_validation=len(va),
                n_test=len(te),
                validation_logloss=log_loss(y[va], pv, labels=model.classes_),
            )
        )
        print("DONE", F, task, head, flush=True)
pd.concat(out).to_csv(
    R / "tables" / f"outer{F}_chrombpnet_predictions.tsv.gz", sep="\t", index=False
)
(D / "audit.json").write_text(
    json.dumps(
        dict(
            status="PASS",
            features=138,
            roles_disjoint=True,
            predictions_reproduced=True,
            tasks=audit,
        ),
        indent=2,
    )
)
