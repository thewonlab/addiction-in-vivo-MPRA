# In vivo MPRA of substance use-associated variants

Downstream analysis and panel-generation code for the Won lab's in vivo massively parallel reporter assay (MPRA) study. Start with the [panel index](panel_index.tsv) to find a figure, its job name or prefix, and any limitations.

- **MPRA data** — [IGVF Data Portal, IGVFDS6236SIMG](https://data.igvf.org/analysis-sets/IGVFDS6236SIMG/) · [DOI](https://doi.org/10.65695/IGVFDS6236SIMG)
- **MPRA processing and quantification** — [in_vivo_MPRA_downstream_analysis](https://github.com/thewonlab/in_vivo_MPRA_downstream_analysis)
- **Selected statistical analyses** — [analysis guide](analysis/README.md)
- **Panel scripts** — [source](source) and [job list](jobs.txt)

## Running the panel scripts

The panel scripts use prepared study tables, including external annotations and previously computed model predictions. This repository contains code and a [SHA-256 manifest](inputs.sha256). The full panel input bundle is separate. Downloading the IGVF MPRA files alone does not populate that bundle. For access to prepared inputs, contact the study authors. Third-party datasets remain subject to their original access terms.

With Python 3, check the entry points or list jobs without downloading data:

```sh
python3 run.py --check
python3 run.py --list
```

For rendering, use Python 3.11 or 3.12 with [these packages](requirements.txt) and R 4.5 with the CRAN and Bioconductor packages in [R_versions.txt](R_versions.txt). Put Rscript on PATH. The example assumes the input directory contains Fig1/tables, Fig2/tables and the other paths in the manifest.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
INPUTS=/path/to/prepared/source
python run.py --inputs "$INPUTS" --check
python run.py --inputs "$INPUTS" --out build/example benchmark mapping
python run.py --inputs "$INPUTS" --out build/all
```

Every run checks the complete input bundle, including shared inputs, and requires a fresh output directory. It copies the inputs and scripts into that directory before executing jobs. Inspect report.tsv, logs/ and each panel folder's plots/. A successful render confirms that a job generated output. The scripts can produce several candidate panels and diagnostics for one figure.

## Reading the index

Figure numbers follow the manuscript. Folder names retain the analysis numbering to preserve relative paths. SuppFig1 and SuppFig2 correspond to Extended Data Figures 1 and 2. The sex analysis is Extended Data Figure 3. SuppFig3 through SuppFig7 correspond to Extended Data Figures 4–8. Multiple panels share scripts across folders.

The redraws start at the table level. The repository does not reconstruct every upstream computation, the trained neural network weights or the final artwork. Extended Data Fig. 1a,b and the manual TF curation in Extended Data Fig. 5d are not covered. The index flags differences in gene models for locus plots and uncertainty in the spatial section selections. For Fig. 2b the histone scores are transformed as log10(1 + x).
