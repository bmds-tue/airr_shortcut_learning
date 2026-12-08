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
that carries its own name with `_data` appended, and needs neither the sequence data nor the
trained models.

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

Each notebook in `notebooks/` reads from its own `<notebook>_data/` directory beside it and
writes to `figures/`.

## Repository contents

- **`notebooks/`** — one notebook per dataset, each paired with its own `_data/` input directory beside it, plus additional scripts.
  - **`mal_id_variance_analysis_data/`** — standardized BCR and TCR V gene count matrices per
    repertoire, specimen metadata, and the cached PVCA results.
  - **`mal_id_eval_data/`** — test prediction scores per locus (BCR, TCR, BCR+TCR), and the
    single-submodel metamodel scores behind Models 1-3 in Supplementary Figure S5.
  - **`shortcut_learning_data/`** — out-of-fold predictions of the random forests on general
    repertoire properties and predicted HLA behind Figure 3A and Supplementary Figure S2, the SHAP
    values of the Influenza forest, the HIV forest on predicted HLA, and the per-class forests on
    general repertoire properties and predicted HLA together, with each repertoire's value of their
    top features and ancestry (Figures 3B, 3C, S2, S3, S4), the TRB rarefaction curves from tcrio
    behind Supplementary Figure S3B, the AFND reference frequencies of the
    HLA alleles in Figure S4, and a copy of Mal-ID's TCR test prediction scores.
  - **`baseline_models_data/`** — test-set predictions of the healthy-control
    random forests behind Figure 3D, and the Mal-ID test fold of each specimen.
  - **`covid19_eval_data/`** — prediction scores, cohort metadata, TCR signature hits, cached
    V gene PCA, and the Mal-ID cohort test scores behind Figure 5A.
  - **`lupus_eval_data/`** — prediction scores.
  - **`t1d_eval_data/`** — prediction scores (trained on Mal-ID data and retrained), baseline
    and DeepRC predictions, HLA typing scores, cohort metadata, train/test split.
  - `paper_figures_common.py` (shared paths, plot style,
  cohort-metadata parsing)
  - `pvca.R`, the R script that computes the principal variance
  component analysis behind Figure 2A, whose results are cached in
  `mal_id_variance_analysis_data/`.
  - `t1d_hla_typing_forest.py`, the script that computes the HLA typing scores behind
  Figure 7 and Supplementary Figure S11, cached in `t1d_eval_data/`.
  - `afnd_region_frequencies.py`, the script that reads the Allele Frequency Net Database (AFND)
  reference of the `ethnicity_inference` project and writes the European and Sub-Saharan African
  frequencies of Figure S4's HLA alleles, cached in `shortcut_learning_data/`.
  - `repertoire_property_forests.py`, the script that trains the forests behind Figures 3A-C and
  Supplementary Figures S2-S4 with the vAIRRify package, on the vAIRRify-processed Mal-ID data; its
  outputs are cached in `shortcut_learning_data/`.
  - `healthy_control_forests.py`, the script that trains the healthy-control random forests
  behind Figure 3D, whose predictions are cached in `baseline_models_data/`.

- **`figures/`** — generated figures for the paper.


## Citation

> Disentangling Biological Signal from Technical Bias in Disease Diagnostics from Adaptive Immune Receptor Repertoires. TODO: Reference to preprint.

Datasets analyzed here come from Zaslavsky et al. (Mal-ID), Milighetti et al. (COVID-19),
Bashford-Rogers et al. (lupus), and Rawat et al. (T1D). The three Mal-ID models were retrained using the code provided in the [Mal-ID respository](https://github.com/maximz/malid).
See the paper for full references. 
