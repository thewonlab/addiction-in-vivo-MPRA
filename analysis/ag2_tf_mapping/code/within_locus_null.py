from pathlib import Path
import os, time, json
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[1]
task = int(os.environ.get("SLURM_ARRAY_TASK_ID", "0"))
cl = ["Enhancing", "Silencing"][task // 2]
rule = ["top3", "q090_or_top3"][task % 2]
start = time.time()
d = pd.read_csv(R / "tables" / f"selected_{cl}_{rule}.tsv.gz", sep="\t")
a = pd.read_csv(R / "inputs/variant_annotations.tsv", sep="\t")
ids = sorted(a.loc[a.EmVar.eq(cl + " emVar"), "eid"])
idx = {e: i for i, e in enumerate(ids)}
bg = pd.read_csv(R / "tables/TF_nonemvar_background.tsv", sep="\t")
tfs = sorted(bg.target)
ti = {t: i for i, t in enumerate(tfs)}
rows = [set() for _ in ids]
for e, t in d[["eid", "target"]].itertuples(index=False, name=None):
    rows[idx[e]].add(ti[t])
mot = pd.read_csv(R / "inputs/motifbreakR_strong_variant_TF_pairs.tsv", sep="\t")
hits = [set() for _ in ids]
for e, t in mot[["eid", "target"]].itertuples(index=False, name=None):
    if e in idx and t in ti:
        hits[idx[e]].add(ti[t])
elig = np.array([bool(h) for h in hits])
den = int(elig.sum())
n = len(ids)
obs = sum(bool(r & h) for r, h in zip(rows, hits))
rowdeg = np.array(list(map(len, rows)))
coldeg = np.bincount([t for r in rows for t in r], minlength=len(tfs))
assert not d.duplicated(["eid", "target"]).any()
# All TFs are scored for all emVars: verify no forbidden positions in null universe.
full = pd.read_parquet(
    R / "tables/all_variant_TF_candidates.parquet", columns=["eid", "target"]
)
u = full[full.eid.isin(ids)].groupby("eid").target.nunique()
assert u.reindex(ids).eq(len(tfs)).all()
ann = a.set_index("eid").loc[ids]
labels = ann.LOC.astype(object)
labels = labels.where(labels.notna(), ["missing_" + e for e in ids])
groups = [np.flatnonzero(labels.to_numpy() == v) for v in labels.unique()]
locus_degrees = [
    np.bincount([t for i in gg for t in rows[i]], minlength=len(tfs)) for gg in groups
]
changed = np.zeros(n, dtype=bool)
variant_sum = np.zeros(n)
minhit = np.ones(n)
maxhit = np.zeros(n)
sample_count = 0


def sweep(state, rng):
    # Symmetric Curveball row trades, preserving both row and column degree exactly.
    for gg in groups:
        if len(gg) < 2:
            continue
        for i, j in gg[rng.integers(len(gg), size=(len(gg), 2))]:
            if i == j:
                continue
            ra, rb = state[i], state[j]
            common = ra & rb
            onlya = ra - rb
            onlyb = rb - ra
            if not onlya or not onlyb:
                continue
            pool = list(onlya | onlyb)
            rng.shuffle(pool)
            k = len(onlya)
            state[i] = common | set(pool[:k])
            state[j] = common | set(pool[k:])


samples = []
diagnostics = []
for chain in range(4):
    rng = np.random.default_rng(20261130 + task * 100 + chain)
    state = [r.copy() for r in rows]
    for _ in range(30):
        sweep(state, rng)
    counts = []
    edge_overlap = []
    for rep in range(500):

        for _ in range(5):
            sweep(state, rng)
        vv = np.array([int(bool(r & h)) for r, h in zip(state, hits)])
        counts.append(int(vv.sum()))
        variant_sum += vv
        minhit = np.minimum(minhit, vv)
        maxhit = np.maximum(maxhit, vv)
        sample_count += 1
        changed |= np.array([r != o for r, o in zip(state, rows)])
        if rep % 50 == 0:
            edge_overlap.append(
                sum(len(r & o) for r, o in zip(state, rows)) / max(1, sum(rowdeg))
            )
    assert np.array_equal(np.array(list(map(len, state))), rowdeg)
    assert np.array_equal(
        np.bincount([t for r in state for t in r], minlength=len(tfs)), coldeg
    )
    for gg, cc in zip(groups, locus_degrees):
        assert np.array_equal(
            np.bincount([t for i in gg for t in state[i]], minlength=len(tfs)), cc
        )
    samples.extend(
        dict(
            cohort=cl, rule=rule, chain=chain, replicate=i, recovered=v, denominator=den
        )
        for i, v in enumerate(counts)
    )
    diagnostics.append(
        dict(
            chain=chain,
            mean=float(np.mean(counts)),
            sd=float(np.std(counts)),
            lag1=float(np.corrcoef(counts[:-1], counts[1:])[0, 1]),
            edge_overlap=edge_overlap,
        )
    )
    print(task, chain, diagnostics[-1], time.time() - start, flush=True)
pd.DataFrame(samples).to_csv(
    R / "tables" / f"within_locus_null_{cl}_{rule}.tsv", sep="\t", index=False
)
(R / "tables" / f"within_locus_null_{cl}_{rule}.json").write_text(
    json.dumps(
        dict(
            cohort=cl,
            rule=rule,
            n_all_variants=n,
            n_testable_variants=den,
            n_TFs=len(tfs),
            n_edges=int(sum(rowdeg)),
            observed=obs,
            row_column_degree_verified=True,
            locus_TF_degree_verified=True,
            n_clusters=len(groups),
            missing_locus_variants=int(ann.LOC.isna().sum()),
            n_variants_changed=int(changed.sum()),
            n_testable_variants_changed=int((changed & elig).sum()),
            n_testable_variable_recovery=int(((maxhit > minhit) & elig).sum()),
            burn_sweeps=30,
            between_samples_sweeps=5,
            trades_per_sweep=n,
            chains=diagnostics,
            elapsed=time.time() - start,
        ),
        indent=2,
    )
)
print("DONE", flush=True)

pd.DataFrame(
    dict(
        eid=ids,
        cluster=labels.to_numpy(),
        eligible=elig,
        K=rowdeg,
        observed=[int(bool(r & h)) for r, h in zip(rows, hits)],
        null_mean=variant_sum / sample_count,
        selection_changed=changed,
        recovery_varies=maxhit > minhit,
    )
).to_csv(R / "tables" / f"within_locus_variants_{cl}_{rule}.tsv", sep="\t", index=False)
