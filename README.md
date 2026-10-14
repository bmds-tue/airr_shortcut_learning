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
The notebooks read prediction scores, cached data, and metadata
from `data/` and need neither the sequence data nor the trained models.

## Scripts for paper figures

| Notebook | Dataset | Figures |
|---|---|---|
| TODO | Mal-ID data, Zaslavsky et al. | 2, S1 |
| TODO | Mal-ID data, Zaslavsky et al. | 3, S2, S3, S4 |
| [`notebooks/mal_id_eval.ipynb`](notebooks/mal_id_eval.ipynb) | Mal-ID data, Zaslavsky et al. | 4, S5 |
| [`notebooks/covid19_eval.ipynb`](notebooks/covid19_eval.ipynb) | COVID-19, Milighetti et al. | 5, S6, S7, S8, S9 |
| [`notebooks/lupus_eval.ipynb`](notebooks/lupus_eval.ipynb) | Lupus, Bashford-Rogers et al. | 6 |
| [`notebooks/t1d_eval.ipynb`](notebooks/t1d_eval.ipynb) | Type 1 diabetes, Rawat et al. | 7, S10, S11 |

Each notebook in `notebooks/` reads from its own directory under `data/` and writes to `figures/`.

## Repository contents

- **`notebooks/`** — one notebook per main figure, plus `paper_figures_common.py` (shared paths,
  plot style, cohort-metadata parsing).
- **`data/`** — inputs, one directory per dataset:
  - **`mal_id/`** — test prediction scores per locus (BCR, TCR, BCR+TCR).
  - **`covid19/`** — prediction scores, cohort metadata, TCR signature hits, cached V gene PCA.
  - **`lupus/`** — prediction scores.
  - **`t1d/`** — prediction scores (trained on Mal-ID data and retrained), baseline, DeepRC and
    HLA-baseline predictions, cohort metadata, train/test split.
- **`figures/`** — generated figures for the paper, each written in both formats:
  - **`pdf/`** — vector, as used in the manuscript.
  - **`png/`** — raster, for quick viewing.


## Citation

> Disentangling Biological Signal from Technical Bias in Disease Diagnostics from Adaptive Immune Receptor Repertoires. TODO: Reference to preprint.

Datasets analyzed here come from Zaslavsky et al. (Mal-ID), Milighetti et al. (COVID-19),
Bashford-Rogers et al. (lupus), and Rawat et al. (T1D). The three Mal-ID models were retrained using the code provided in the [Mal-ID respository](https://github.com/maximz/malid).
See the paper for full references. 
