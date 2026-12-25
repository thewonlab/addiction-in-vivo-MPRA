#!/usr/bin/env python3
"""Recompute and render the accepted SUD vs Other exploratory figures, offline."""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import runpy
import numpy as np
import pandas as pd
import scipy
import matplotlib
from scipy.stats import fisher_exact, false_discovery_control, hypergeom
from scipy.stats.contingency import odds_ratio

CODE = Path(__file__).resolve().parent
ROOT = CODE.parent
BASE = ROOT / "tables/sud_vs_other"
ORDER = [
    ("Rexach2024", "AD"),
    ("Rexach2024", "bvFTD"),
    ("Rexach2024", "PSP"),
    ("SCZ2024", "SCZ"),
    ("Bipolar2022", "BD"),
    ("MDD2025", "MDD"),
]
TARGETS = [
    "All emVar-mapped",
    "Pleiotropic",
    "Alcohol-specific",
    "Smoking-specific",
    "Cannabis-specific",
]
STEMS = [
    "heatmap_four_studies_all",
    "OR_four_studies_combined",
    "UpSet_all_emvar_mapped_with_categories",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "plots/regenerated",
        help="Figure output folder; default: SuppFig6/plots/regenerated",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=BASE,
        help="Output statistics/validation folder",
    )
    args = parser.parse_args()
    out = args.output_dir.resolve()
    inp = BASE
    ref = BASE / "reference"
    table_out = args.results_dir.resolve()
    require(out not in [BASE, inp, ref], "Choose a separate output folder.")
    out.mkdir(parents=True, exist_ok=True)
    table_out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((BASE / "input_checksums.json").read_text())
    for rel, expected in manifest.items():
        require(
            hashlib.sha256((BASE / rel).read_bytes()).hexdigest() == expected,
            f"Input checksum mismatch: {rel}",
        )
    gs = pd.read_csv(inp / "disease_gene_sets.tsv.gz", sep="\t")
    mp = pd.read_csv(inp / "MPRA_target_gene_sets.tsv", sep="\t")
    metadata = pd.read_csv(inp / "study_metadata.tsv", sep="\t").set_index(
        ["study", "disease"]
    )
    expected = pd.read_csv(ref / "fisher_results.tsv", sep="\t")
    expected = expected.set_index(["study", "disease", "target"])
    targets = {t: set(mp.loc[mp.set_name.eq(t), "gene"]) for t in TARGETS}
    require(
        [len(targets[t]) for t in TARGETS] == [657, 187, 286, 156, 3],
        "Unexpected target sizes",
    )
    rows = []
    for study, disease in ORDER:
        part = gs[gs.study.eq(study) & gs.disease.eq(disease)]
        pos = set(part.loc[part.kind.eq("pos"), "gene"])
        bg = set(part.loc[part.kind.eq("bg"), "gene"])
        require(pos <= bg, f"DEGs outside background: {study}/{disease}")
        meta = metadata.loc[(study, disease)]
        require(
            len(pos) == meta.reference_n and len(bg) == meta.background_n,
            "Unexpected study set sizes",
        )
        for t in TARGETS:
            target = targets[t] & bg
            a, b, c, d = (
                len(target & pos),
                len(target - pos),
                len(pos - target),
                len(bg - (target | pos)),
            )
            table = np.array([[a, b], [c, d]], dtype=int)
            sample, p = fisher_exact(table, alternative="greater")
            require(
                np.isclose(
                    p,
                    hypergeom.sf(a - 1, len(bg), len(pos), len(target)),
                    rtol=1e-10,
                    atol=1e-15,
                ),
                "Fisher/hypergeometric mismatch",
            )
            conditional = odds_ratio(table, kind="conditional")
            ci = conditional.confidence_interval(confidence_level=0.95)
            old = expected.loc[(study, disease, t)]
            require(
                [a, b, c, d] == [old.a, old.b, old.c, old.d],
                f"Contingency mismatch: {study}/{disease}/{t}",
            )
            require(
                set(str(old.overlap_genes).split(";")) - {"", "nan"} == target & pos,
                "Overlap gene mismatch",
            )
            rows.append(
                dict(
                    study=study,
                    disease=disease,
                    region=meta.region,
                    direction="combined",
                    target=t,
                    input_target_n=len(targets[t]),
                    tested_target_n=len(target),
                    excluded_target_n=len(targets[t] - bg),
                    reference_n=len(pos),
                    background_n=len(bg),
                    intersection_n=a,
                    a=a,
                    b=b,
                    c=c,
                    d=d,
                    odds_ratio=sample,
                    p_enrichment=p,
                    conditional_OR=conditional.statistic,
                    CI95_low=ci.low,
                    CI95_high=ci.high,
                    overlap_genes=";".join(sorted(target & pos)),
                    q_BH_original_95=old.q_BH_original_95,
                    q_BH_joint_285=old.q_BH_joint_285,
                    original_BH_family_n=95,
                )
            )
    result = pd.DataFrame(rows)
    result["q_BH_selected_30"] = false_discovery_control(result.p_enrichment.to_numpy())
    result["BH_family_n"] = 30
    ordered = expected.loc[
        pd.MultiIndex.from_frame(result[["study", "disease", "target"]])
    ]
    for col in [
        "odds_ratio",
        "p_enrichment",
        "conditional_OR",
        "CI95_low",
        "CI95_high",
        "q_BH_selected_30",
    ]:
        require(
            np.allclose(
                result[col], ordered[col], rtol=1e-9, atol=1e-12, equal_nan=True
            ),
            f"Reference statistics mismatch: {col}",
        )
    result.to_csv(table_out / "fisher_results.tsv", sep="\t", index=False)
    env = dict(
        OUT=out,
        INPUT=inp,
        TABLE_OUT=table_out,
        r=result,
        order=ORDER,
        targets=TARGETS,
        directions={"combined": "All"},
        tsets=targets,
        labels=[
            "Rexach INS · AD",
            "Rexach INS · bvFTD",
            "Rexach INS · PSP",
            "SCZ2024 PFC · SCZ",
            "Bipolar2022 sACC · BD",
            "MDD2025 sACC · MDD",
        ],
    )
    for script in [
        "sud_vs_other_plot_heatmap.py",
        "sud_vs_other_plot_or.py",
        "sud_vs_other_plot_upset.py",
    ]:
        runpy.run_path(str(CODE / script), init_globals=env, run_name="__main__")
    stem = STEMS[2]
    for suffix in ["membership", "counts"]:
        actual = pd.read_csv(table_out / f"{stem}_{suffix}.tsv", sep="\t")
        saved = pd.read_csv(ref / f"{stem}_{suffix}.tsv", sep="\t")
        pd.testing.assert_frame_equal(actual, saved, check_dtype=False)
    require(
        len(pd.read_csv(table_out / f"{stem}_membership.tsv", sep="\t")) == 167,
        "Expected 167 UpSet genes",
    )
    for stem in STEMS:
        for ext in ["png", "pdf"]:
            require(
                (out / f"{stem}.{ext}").stat().st_size > 1000,
                f"Missing output {stem}.{ext}",
            )
    report = dict(
        status="PASS",
        fisher_tests=30,
        upset_genes=167,
        upset_intersections=22,
        figures=6,
        statistics_match_reference=True,
        upset_tables_match_reference=True,
        input_checksums_verified=True,
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            pandas=pd.__version__,
            scipy=scipy.__version__,
            matplotlib=matplotlib.__version__,
        ),
    )
    (table_out / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
