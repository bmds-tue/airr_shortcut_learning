# Disentangling Disease Signal from Confounding in Diagnostics from Adaptive Immune Receptor Repertoires

Code and data to reproduce the figures of the paper *Disentangling Disease Signal from Confounding in
Diagnostics from Adaptive Immune Receptor Repertoires*. TODO: Link to preprint.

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

Each notebook draws the figures of one dataset from the cached inputs in the directory beside it,
`notebooks/<notebook>_files/`, and writes them to `figures/` (`pdf/` and `png/`). The notebooks need
neither the sequence data nor the trained models, and are committed with their outputs.

| Notebook | Dataset | Figures |
|---|---|---|
| [`mal_id_variance_analysis.ipynb`](notebooks/mal_id_variance_analysis.ipynb) | Mal-ID, Zaslavsky et al. | 2, S1 |
| [`shortcut_learning.ipynb`](notebooks/shortcut_learning.ipynb) | Mal-ID, Zaslavsky et al. | 3, S2, S3, S4 |
| [`mal_id_eval.ipynb`](notebooks/mal_id_eval.ipynb) | Mal-ID, Zaslavsky et al. | 4, S5 |
| [`covid19_eval.ipynb`](notebooks/covid19_eval.ipynb) | COVID-19, Milighetti et al. | 5, S6, S7, S8, S9 |
| [`lupus_eval.ipynb`](notebooks/lupus_eval.ipynb) | Lupus, Bashford-Rogers et al. | 6 |
| [`t1d_eval.ipynb`](notebooks/t1d_eval.ipynb) | Type 1 diabetes, Rawat et al. | 7, S10, S11 |

The cached inputs of Figures 2, 3 and S2-S4 can be recomputed from Mal-ID's public sequence data; the
notebooks `mal_id_variance_analysis.ipynb` and `shortcut_learning.ipynb` describe how.

## Repository contents

- **`notebooks/`** — the notebooks, each with its `<notebook>_files/` directory holding its cached inputs
  and the scripts that compute them:
  - `mal_id_variance_analysis_files/` — BCR and TCR V gene counts per repertoire, specimen metadata and
    PVCA results, with the scripts that count the V genes from the sequence data and compute the PVCA.
  - `shortcut_learning_files/` — out-of-fold predictions and SHAP values of the random forests on TCR
    repertoire properties, sequencing runs of the TCR libraries, AFND allele frequencies, Mal-ID's TCR
    scores and predictions of the healthy-control forests, with the scripts that compute them.
  - `mal_id_eval_files/` — Mal-ID's test prediction scores per locus (BCR, TCR, BCR+TCR), its single-submodel
    metamodel scores, its scores of the influenza day-0 (pre-vaccination) specimens that serve as controls in
    the Influenza tiles of Figures 4 and S5 (metamodel and single-submodel metamodels), and the
    sequencing-run set of each HIV-study specimen, which defines the HIV batches in Figures 4 and S5.
  - `covid19_eval_files/` — prediction scores, cohort metadata, TCR signature hits, V gene PCA, Mal-ID
    cohort test scores and the sequencing run of each specimen, with the script that reads the runs
    from the SRA read names.
  - `lupus_eval_files/` — prediction scores of Mal-ID's models on all sequences, without the FR1/CDR1
    requirement of Mal-ID's ETL.
  - `t1d_eval_files/` — prediction scores (Mal-ID trained and retrained), baseline and DeepRC
    predictions, HLA typing scores, cohort metadata and train/test split, with the script that computes
    the HLA typing scores.
  - Shared code: paths, plot style and cohort-metadata parsing for all notebooks, and Mal-ID's selection
    of specimens, sequencing runs and isotypes on its public AIRR files.
- **`figures/`** — the figures written by the notebooks.

## Citation

> Disentangling Disease Signal from Confounding in Diagnostics from Adaptive Immune Receptor
> Repertoires. TODO: Reference to preprint.

The datasets analysed come from Zaslavsky et al. (Mal-ID), Milighetti et al. (COVID-19), Bashford-Rogers
et al. (lupus) and Rawat et al. (T1D); see the paper for full references. The Mal-ID models were
retrained with the code of the [Mal-ID repository](https://github.com/maximz/malid).
