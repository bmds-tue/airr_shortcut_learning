"""HLA typing score of the Rawat et al. test subjects, used by Figure 7 and Supplementary Figure S11.

A random forest on each subject's typed HLA alleles, trained on the training split of
`t1d_eval_files/train_test_split.tsv` in the setup of the Figure 7 random forest baselines (200
trees, class_weight="balanced_subsample"). The input is the microarray-imputed genotype in the
`allele_designation` column (loci A, B, C, DRB1, DQA1, DQB1, DPA1 and DPB1 at two-field
resolution), one-hot encoded per allele: presence, not dosage, since a locus listing one allele
does not say whether the subject is homozygous or the second call is missing. Subjects without
HLA typing get all-zero features. The score is the mean predicted T1D probability of 20 forests
(seeds 0-19).

The cached `t1d_eval_files/hla_typing_test_scores.tsv` was written with scikit-learn 1.9.1. Other
scikit-learn versions grow different trees from the same seeds: with 1.2.2, as pinned in
environment.yml, single scores differ by up to 0.023.

Run from anywhere:  python notebooks/t1d_eval_files/t1d_hla_typing_forest.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import MultiLabelBinarizer

DATA_DIR = Path(__file__).resolve().parent  # t1d_eval_files/, beside the notebook
LOCI = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]
N_SEEDS = 20


def hla_features(split):
    """One column per allele; untyped subjects are all zero."""
    alleles = split["allele_designation"].fillna("").str.split(r",\s*").apply(
        lambda calls: sorted({a.removeprefix("HLA-") for a in calls
                              if a.removeprefix("HLA-").split("*")[0] in LOCI})
    )
    mlb = MultiLabelBinarizer()
    return pd.DataFrame(mlb.fit_transform(alleles), columns=mlb.classes_, index=split.index)


def main():
    split = pd.read_csv(DATA_DIR / "train_test_split.tsv", sep="\t")
    X = hla_features(split)
    y = (split["disease_diagnosis"].str.strip() == "type 1 diabetes mellitus").astype(int)
    train = split["dataset_split_stratified"] == "train"
    test = split["dataset_split_stratified"] == "test"
    scores = np.mean([
        RandomForestClassifier(n_estimators=200, class_weight="balanced_subsample", random_state=seed,
                               n_jobs=-1).fit(X[train], y[train]).predict_proba(X[test])[:, 1]
        for seed in range(N_SEEDS)
    ], axis=0)
    out = pd.DataFrame({"subject_id": split.loc[test, "subject_id"].to_numpy(), "hla_typing_score": scores})
    out.to_csv(DATA_DIR / "hla_typing_test_scores.tsv", sep="\t", index=False)
    print(f"wrote {len(out)} test subjects to {DATA_DIR / 'hla_typing_test_scores.tsv'}")


if __name__ == "__main__":
    main()
