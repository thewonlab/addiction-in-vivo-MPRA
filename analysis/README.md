# Statistical analyses

These scripts document selected steps upstream of the panel redraws. They operate on study-specific intermediate files. Run them in a scratch copy, as outputs from earlier runs can be overwritten. Use the main requirements plus joblib, pyarrow and statsmodels for the Python analyses. Only load trusted pickle files.

## Sex-stratified MPRA and interaction tests

Use R with mpra, limma, dplyr, stringr, tidyr, lme4, lmerTest, argparse and jsonlite. The count and metadata files share a prefix followed by _RNA.csv, _DNA.csv and _meta.csv. The configuration supplies thresholds.mpralm.logfc_thre_active and thresholds.mpralm.logfc_thre_allelic.

```sh
Rscript sex/D17.0.Sex_specificity.R --input_file counts --prefix pooling_scheme_3 --config_json config.json --output_dir results
```

The script tests sex interactions for allelic effects and element activity and makes sex-stratified calls. The additional D17.3 script computes within-emVar multiple-test summaries using the pooled EmVar_summary.csv and sex-specific outputs. Pass --mpralm_dir results/mpralm. For the nominal interaction counts displayed in Extended Data Fig. 3 use the sex redraw job.

## Colocalization

Set MPRA_COLOC_ROOT to a writable analysis workspace. Review the two 00 configuration files for the expected GWAS, eQTL and European reference-panel paths under Reference/ and the prepared overlaps under analysis/eQTL_overlap/. Install data.table, coloc and susieR and make PLINK available. Run Coloc scripts 01–04 to prepare candidate tests and harmonized inputs. Scripts 05 and 06 in Coloc and Coloc_SUSIE fit and combine results for the respective methods. Inspect the parse_args defaults for source, trait, chromosome and batch settings. These scripts require the corresponding external summary statistics and LD panel.

## Prediction models

Run commands from the corresponding module directory. Create inputs/, tables/, figures/, models/ and provenance/ there. Model fitting is separate from the benchmark job, which uses saved held-out predictions.

- **threefold_setup** — Supply allele_metadata.tsv, variant_data.tsv.gz, ag_embeddings.npy, kmer_features.npy and track_features.pkl in inputs/. Array rows follow allele metadata order. Both metadata tables contain outer0_role through outer2_role. Run python code/train.py --fold 0 and repeat for folds 1 and 2. The script includes exploratory baselines. The AG Ridge model corresponds to AG logRD.
- **chrombpnet_mean_difference** — Use this 138-feature model for the final ChromBPNet comparison. The older signed and absolute difference baseline in threefold_setup omits the allele mean. In config.json set source_root to the threefold_setup directory and chrombpnet_root to the directory with summary_manifest.tsv and summary/ containing the 46 model outputs. Run python code/prepare_mean.py followed by SLURM_ARRAY_TASK_ID=0 python code/train.py, repeating training for 1 and 2.
- **ag2_patterns** — Run python code/analyze.py with analyzed_variants.tsv and conditions.tsv in inputs/ and condition-specific score matrices and catalogs in tables/. This screens regulatory tracks across the six tissue conditions.
- **ag2_tf_mapping** — Supply variant_annotations.tsv, UBERON_0001870_catalog.tsv, frontal_TF_scores_A2_minus_A1.parquet and motifbreakR_strong_variant_TF_pairs.tsv in inputs/. Run python code/prepare_top3.py, then SLURM_ARRAY_TASK_ID=0 python code/within_locus_null.py for enhancing and repeat with 2 for silencing. The null preserves TF and variant degrees within loci.
- **ag2_gene_validation** — Run python code/analyze.py with variant_annotations.tsv, conditions.tsv and final_figure_gene_mapping_evidence.tsv in inputs/, condition-specific *_all_genes.parquet in tables/ and *_emvar_calibrated_candidates.parquet in nonemvar_calibration/tables/. The calibrated scores are used for descriptive plots. Gene ranking uses absolute raw effects.

Pretrained-model inference, embedding generation and encoder fine-tuning are outside this release. The intermediate inputs for these modules differ from the redraw inputs listed in the root manifest.
