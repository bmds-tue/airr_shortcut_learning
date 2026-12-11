# Disentangling Biological Signal from Technical Bias in Disease Diagnostics from AIRRs

This repository contains the code and data to reproduce the figures in the paper *Disentangling Biological Signal from Technical Bias in Disease Diagnostics from Adaptive Immune Receptor Repertoires*. TODO: Link to preprint.


## Installation

```bash
conda env create -f environment.yml
conda activate airr_shortcut_eval
```

Or with pip (Python 3.9):

```bash
python3.9 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

```bash
cd notebooks
jupyter lab
```

The notebooks are committed with their outputs, so the figures are also visible without running anything.
Each notebook reads prediction scores, cached data, and metadata from the directory beside it
that carries its own name with `_files` appended, and needs neither the sequence data nor the
trained models.

## Recomputing the cached inputs from the Mal-ID sequence data

The inputs of Figure 2 are computed from the public AIRR files of the Mal-ID data (Zaslavsky et al.),
which this repository does not ship. Download `metadata.tsv` and the directory `airr_format/` (BCR and
TCR, one file per participant) from Synapse project
[syn61987835](https://www.synapse.org/Synapse:syn61987835) into `data/mal_id/` (or set the
environment variable `MALID_DATA_DIR` to where they are). The files hold every sample, sequencing run
and library of each participant; `notebooks/malid_airr_selection.py` keeps the rows Mal-ID's models
used: its specimens, the sequencing runs its ETL keeps for the HIV cohort, its BCR isotypes (IgG, IgA,
IgD, IgM; no gDNA or IgE libraries) and productive rearrangements. Then, from the repository root:

```bash
# Figure 2: V gene counts per specimen (~47 GB of AIRR files; ~1.5 h with 20 workers), then the PVCA
python notebooks/mal_id_variance_analysis_files/count_vgenes.py --workers 20
Rscript notebooks/mal_id_variance_analysis_files/pvca.R
```

## Reproducing the paper figures

| Notebook | Dataset | Figures |
|---|---|---|
| [`notebooks/mal_id_variance_analysis.ipynb`](notebooks/mal_id_variance_analysis.ipynb) | Mal-ID data, Zaslavsky et al. | 2, S1 |
| [`notebooks/shortcut_learning.ipynb`](notebooks/shortcut_learning.ipynb) | Mal-ID data, Zaslavsky et al. | 3A, 3B, 3C, S2, S3, S4 |
| [`notebooks/baseline_models.ipynb`](notebooks/baseline_models.ipynb) | Mal-ID data, Zaslavsky et al. | 3D |
| [`notebooks/mal_id_eval.ipynb`](notebooks/mal_id_eval.ipynb) | Mal-ID data, Zaslavsky et al. | 4, S5 |
| [`notebooks/covid19_eval.ipynb`](notebooks/covid19_eval.ipynb) | COVID-19, Milighetti et al. | 5, S6, S7, S8, S9 |
| [`notebooks/lupus_eval.ipynb`](notebooks/lupus_eval.ipynb) | Lupus, Bashford-Rogers et al. | 6 |
| [`notebooks/t1d_eval.ipynb`](notebooks/t1d_eval.ipynb) | Type 1 diabetes, Rawat et al. | 7, S10, S11 |

Each notebook in `notebooks/` reads from its own `<notebook>_files/` directory beside it and
writes to `figures/`.

## Repository contents

- **`notebooks/`** — one notebook per dataset, each paired with its own `_files/` directory beside it, which holds its inputs and the scripts that compute them.
  - **`mal_id_variance_analysis_files/`** — BCR and TCR V gene counts per repertoire (clones per
    V gene, and standardized), specimen metadata, and the cached PVCA results, together with
    `count_vgenes.py`, the script that counts the V genes from the AIRR files, and `pvca.R`, the R
    script that computes the principal variance component analysis behind Figure 2A.
  - **`mal_id_eval_files/`** — test prediction scores per locus (BCR, TCR, BCR+TCR), and the
    single-submodel metamodel scores behind Models 1-3 in Supplementary Figure S5.
  - **`shortcut_learning_files/`** — out-of-fold predictions of the random forests on general
    repertoire properties and predicted HLA behind Figure 3A and Supplementary Figure S2, the SHAP
    values of the Influenza forest, the HIV forest on predicted HLA, and the per-class forests on
    general repertoire properties and predicted HLA together, with each repertoire's value of their
    top features and ancestry (Figures 3B, 3C, S2, S3, S4), the TRB rarefaction curves from tcrio
    behind Supplementary Figure S3B, the AFND reference frequencies of the
    HLA alleles in Figure S4, and a copy of Mal-ID's TCR test prediction scores, together with
    `repertoire_property_forests.py`, the script that trains the forests behind Figures 3A-C and
    Supplementary Figures S2-S4 with the vAIRRify package, on the vAIRRify-processed Mal-ID data,
    and `afnd_region_frequencies.py`, the script that reads the Allele Frequency Net Database (AFND)
    reference of the `ethnicity_inference` project and writes the European and Sub-Saharan African
    frequencies of Figure S4's HLA alleles.
  - **`baseline_models_files/`** — test-set predictions of the healthy-control
    random forests behind Figure 3D, and the Mal-ID test fold of each specimen, together with
    `healthy_control_forests.py`, the script that trains those forests.
  - **`covid19_eval_files/`** — prediction scores, cohort metadata, TCR signature hits, cached
    V gene PCA, and the Mal-ID cohort test scores behind Figure 5A.
  - **`lupus_eval_files/`** — prediction scores.
  - **`t1d_eval_files/`** — prediction scores (trained on Mal-ID data and retrained), baseline
    and DeepRC predictions, HLA typing scores, cohort metadata, train/test split, together with
    `t1d_hla_typing_forest.py`, the script that computes the HLA typing scores behind Figure 7
    and Supplementary Figure S11.
  - `paper_figures_common.py`, shared by all notebooks (paths, plot style, cohort-metadata
    parsing).
  - `malid_airr_selection.py`, Mal-ID's selection of specimens, sequencing runs and isotypes on its
    public AIRR files, shared by the scripts that compute the inputs from the sequence data.

- **`figures/`** — generated figures for the paper.


## Citation

> Disentangling Biological Signal from Technical Bias in Disease Diagnostics from Adaptive Immune Receptor Repertoires. TODO: Reference to preprint.

Datasets analyzed here come from Zaslavsky et al. (Mal-ID), Milighetti et al. (COVID-19),
Bashford-Rogers et al. (lupus), and Rawat et al. (T1D). The three Mal-ID models were retrained using the code provided in the [Mal-ID respository](https://github.com/maximz/malid).
See the paper for full references. 
