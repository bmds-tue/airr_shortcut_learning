"""Random forests behind Figure 3D, trained on the V gene usage of healthy controls only.

Each healthy control of the Mal-ID data is labelled with the disease of its batch: the one
disease of a batch that holds controls and patients, or "Healthy" for a batch of controls only.
Batches without controls are left out. Following Mal-ID's own cross-validation split, one forest
per Mal-ID test fold is trained on the controls outside that fold and scored on every repertoire
of the fold, controls and patients alike. Mal-ID assigns whole participants to test folds, so no
participant is both trained on and scored. There is one set of forests per locus (BCR, TCR).

The 37 influenza day-0 (pre-vaccination) specimens, which Mal-ID does not use, are added as healthy
controls of the Flu vaccine UPenn 2021 batch (flu_day0_specimens.tsv, counted by
count_flu_day0_vgenes.py). That batch then holds controls and patients (day 7), so its controls are
labelled Influenza, a fifth class. Each day-0 specimen is in the test fold of its participant's day-7
specimen, so no participant's day 0 is trained on while its day 7 is scored. The row order of
flu_day0_specimens.tsv (by fold, then participant) is the order of the day-0 training rows, which the
forests' bootstrap draws depend on.

V gene matrices: Figure 2's clone counts plus the day-0 counts, log1p -> L2 per specimen ->
standardized per V gene over all specimens, as Figure 2 scales its matrices.

Forests: 500 trees, class_weight="balanced", random_state=0.

Inputs: mal_id_variance_analysis_files/{specimen_metadata.tsv,{bcr,tcr}_vgene_counts.csv},
shortcut_learning_files/flu_day0_{specimens.tsv,{bcr,tcr}_vgene_counts.csv},
shortcut_learning_files/malid_test_folds.tsv (the test fold of each specimen in Mal-ID's
in_house_peak_disease_timepoints split, as its models used it: the fold_id of Mal-ID's BCR and TCR
test predictions, mal_id_eval_files/prediction_scores_BCR.tsv and malid_prediction_scores_TCR.tsv,
which agree; the same folds as the forests of Figure 3A-C). Two Stanford Blood Center controls
Mal-ID selected but never scored, M64-082 and M64-084, have no fold and are left out, as in
Figure 3A-C. (The fold column of Mal-ID's public metadata.tsv differs from these folds for 97
specimens.)
Output: shortcut_learning_files/healthy_control_forest_test_predictions.tsv

The cached output was written with scikit-learn 1.9.1, which reproduces it exactly. Other
scikit-learn versions grow different trees from the same seed: with 1.2.2, as pinned in
environment.yml, single fold AUCs differ by up to 0.05.

Run from anywhere:  python notebooks/shortcut_learning_files/healthy_control_forests.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import Normalizer, StandardScaler

HERE = Path(__file__).resolve().parent
MATRICES = HERE.parent / "mal_id_variance_analysis_files"
DATA_DIR = HERE  # shortcut_learning_files/, beside the notebook
HEALTHY = "Healthy/Background"
FLU_BATCH = "Flu vaccine UPenn 2021"
LABELS = ["Healthy", "HIV", "Lupus", "T1D", "Influenza"]


def scale(counts):
    """log1p, then L2 normalization per specimen, then standardization per V gene (as count_vgenes.py)."""
    x = StandardScaler().fit_transform(Normalizer(norm="l2").fit_transform(np.log1p(counts.to_numpy())))
    return pd.DataFrame(x, index=counts.index, columns=counts.columns)


def batch_labels(meta):
    """Label of each batch with healthy controls: its one disease, else Healthy."""
    labels = {}
    for batch, group in meta.groupby("study_name"):
        if not (group["disease"] == HEALTHY).any():
            continue  # disease-only batch: no controls to train on
        diseases = set(group["disease"]) - {HEALTHY}
        assert len(diseases) <= 1, f"{batch} holds several diseases: {diseases}"
        labels[batch] = diseases.pop() if diseases else "Healthy"
    assert set(labels.values()) == set(LABELS), labels
    return labels


def main():
    meta = pd.read_csv(MATRICES / "specimen_metadata.tsv", sep="\t")
    day0 = pd.read_csv(DATA_DIR / "flu_day0_specimens.tsv", sep="\t")
    assert not day0["specimen_label"].isin(meta["specimen_label"]).any()
    assert (meta.set_index("specimen_label").loc[day0["day7_specimen_label"], "study_name"] == FLU_BATCH).all()
    meta = pd.concat([meta, pd.DataFrame({"specimen_label": day0["specimen_label"], "study_name": FLU_BATCH,
                                          "disease": HEALTHY})], ignore_index=True)
    labels = batch_labels(meta)
    meta = meta[meta["study_name"].isin(labels)].copy()
    meta["batch_label"] = meta["study_name"].map(labels)
    meta["role"] = np.where(meta["disease"] == HEALTHY, "control", "patient")
    meta["true_label"] = np.where(meta["role"] == "control", "Healthy", meta["batch_label"])
    folds = pd.read_csv(DATA_DIR / "malid_test_folds.tsv", sep="\t")
    day7_fold = folds.set_index("specimen_label").loc[day0["day7_specimen_label"], "test_fold"].to_numpy()
    assert (day0["test_fold"].to_numpy() == day7_fold).all(), "a day-0 specimen outside its participant's fold"
    folds = pd.concat([folds, day0[["specimen_label", "test_fold"]]], ignore_index=True)
    meta = meta.merge(folds, on="specimen_label", how="left", validate="one_to_one")
    unscored = meta.loc[meta["test_fold"].isna(), "specimen_label"].tolist()
    assert set(unscored) <= {"M64-082", "M64-084"}, f"repertoires outside Mal-ID's test folds: {unscored}"
    meta = meta.dropna(subset=["test_fold"]).astype({"test_fold": int})
    print("left out, never scored by Mal-ID:", unscored)
    meta = meta.set_index("specimen_label")

    out = []
    for locus in ("BCR", "TCR"):
        counts = pd.concat([pd.read_csv(MATRICES / f"{locus.lower()}_vgene_counts.csv", index_col=0),
                            pd.read_csv(DATA_DIR / f"flu_day0_{locus.lower()}_vgene_counts.csv", index_col=0)])
        x = scale(counts.fillna(0).sort_index(axis=1))
        table = meta[meta.index.isin(x.index)]
        # Controls first, then patients, each in metadata order.
        table = pd.concat([table[table["role"] == "control"], table[table["role"] == "patient"]])
        for k in sorted(table["test_fold"].unique()):
            train = table[(table["role"] == "control") & (table["test_fold"] != k)]
            test = table[table["test_fold"] == k]
            forest = RandomForestClassifier(n_estimators=500, class_weight="balanced", n_jobs=-1,
                                            random_state=0)
            forest.fit(x.loc[train.index].to_numpy(), train["batch_label"].to_numpy())
            proba = np.zeros((len(test), len(LABELS)))
            proba[:, [LABELS.index(c) for c in forest.classes_]] = forest.predict_proba(
                x.loc[test.index].to_numpy())
            pred = test[["study_name", "role", "true_label", "batch_label", "test_fold"]].copy()
            pred[[f"p_{c}" for c in LABELS]] = proba
            out.append(pred.reset_index().assign(feature_set=locus))
    out = pd.concat(out)
    out = out[["feature_set"] + [c for c in out.columns if c != "feature_set"]]
    out.to_csv(DATA_DIR / "healthy_control_forest_test_predictions.tsv", sep="\t", index=False)
    print(f"wrote {len(out)} predictions to {DATA_DIR / 'healthy_control_forest_test_predictions.tsv'}")


if __name__ == "__main__":
    main()
