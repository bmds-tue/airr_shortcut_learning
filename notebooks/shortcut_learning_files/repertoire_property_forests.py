"""Random forests behind Figure 3A-C: disease from general repertoire properties and predicted HLA.

On the TCR (TRB) repertoires of the Mal-ID data, one random forest per disease (one-vs-rest)
is trained on each of three feature sets, following Mal-ID's own cross-validation split: for
each of Mal-ID's three test folds, a forest is trained on the other two folds and scores the
repertoires of that fold. Mal-ID assigns whole participants to test folds, so no participant is
both trained on and scored.

Feature sets (all from the vAIRRify package):
- general: the general repertoire properties, which are V gene usage, J gene usage, V-J pairing
  bias, VDJ recombination statistics (trimming, P and N nucleotides) and repertoire size (reads,
  and expected unique clonotypes at 20k, 48k, 200k and 500k reads from rarefaction);
- hla: HLA allele scores inferred from the TCR repertoire (continuous, 0-1);
- general_hla: both side by side.
The dichotomised HLA carriage (score > 0.5), which vAIRRify uses by default, is also scored
(hla_carriage, general_hla_carriage), so its effect on the HLA forests can be checked.
Every feature set is scored on the same repertoires: those with every block.

Forests: vAIRRify's default baseline forest (400 trees, max_features=0.05, max_depth=10,
class_weight="balanced_subsample", random_state=42).

For the Influenza forest on the general repertoire properties (Figure 3B-C) and the HIV forest on
the predicted HLA scores, the out-of-fold SHAP values of their most important features are cached as
well, with each repertoire's value of those features, batch, disease and ancestry. So is every class's
forest on the general repertoire properties and predicted HLA together (Supplementary Figure S2).

Inputs: the vAIRRify-processed Mal-ID dataset (tcrio format), given as the first argument.
Outputs, in shortcut_learning_files/:
  oof_predictions.tsv          one row per repertoire and feature set; P(class) per disease
  <run>_shap.tsv               one row per repertoire; SHAP value and value of the top features
  <run>_shap_importance.tsv    mean |SHAP| and direction of the top features
  (runs: influenza, hiv_hla, general_hla_<class> for the six classes)
  rarefaction_curves_TRB.tsv.gz  tcrio RarefactionReport curves for the scored TRB repertoires

Needs the vairrify package (and tcrio, shap); written with scikit-learn 1.8.0, shap 0.48.0.

Run from anywhere:
    python notebooks/shortcut_learning_files/repertoire_property_forests.py /path/to/vairrify/data/processed/zaslavsky
"""
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl

import vairrify as vf
from vairrify.features import FEATURE_BLOCKS, FeatureBlock
from tcr_io import operations as ops

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE
LOCUS = "TRB"
CV_COLUMN = "malid_cross_validation_fold_id_when_in_test_set"
GENERAL = ["V genes", "J genes", "VJ bias", "VDJ stats", "depth"]
HLA_SCORES = "HLA scores"
HLA_CARRIAGE = "HLA"  # vAIRRify's own block: carriage, score > 0.5
FEATURE_SETS = {
    "general": GENERAL,
    "hla": [HLA_SCORES],
    "general_hla": GENERAL + [HLA_SCORES],
    "hla_carriage": [HLA_CARRIAGE],
    "general_hla_carriage": GENERAL + [HLA_CARRIAGE],
}
# SHAP runs: output file stem -> (feature set, target class). The top SHAP_TOP features are cached per run.
SHAP_RUNS = {"influenza": ("general", "Influenza"), "hiv_hla": ("hla", "HIV")}
# Supplementary Figure S2: every class on the general repertoire properties and predicted HLA together.
S2_CLASSES = {"hiv": "HIV", "t1d": "T1D", "lupus": "Lupus", "covid19": "Covid19", "influenza": "Influenza",
              "healthy": "Healthy/Background"}
SHAP_RUNS.update({f"general_hla_{slug}": ("general_hla", cls) for slug, cls in S2_CLASSES.items()})
SHAP_TOP = 20

# The continuous HLA scores, as a block of their own beside vAIRRify's dichotomised one.
FEATURE_BLOCKS[HLA_SCORES] = FeatureBlock(
    HLA_SCORES, "biological", "inferred HLA allele score (0-1)",
    lambda ds: ds.get_result(ops.RepertoireHlaInference.inferred_hla).read(),
    ops.RepertoireHlaInference.inferred_hla,
)


def subset(reps, blocks):
    """The repertoires with only the columns of `blocks`."""
    keep = np.isin(reps.block_of, blocks)
    return replace(reps, features=list(blocks), X=reps.X[:, keep], block_of=reps.block_of[keep],
                   feature_names=[f for f, k in zip(reps.feature_names, keep) if k])


def design(reps, exclude):
    return reps.design(label="disease", batch="study_name", covariates=["age", "sex", "ancestry"],
                       exclude=exclude)


def write_shap(stem, shap_res, shap_rows, block):
    """One row per repertoire scored (every one: Mal-ID's folds each hold both classes): the SHAP value and
    the value of each top feature, with the repertoire's batch, disease and ancestry."""
    feats = shap_res.table["feature"].to_list()
    assert len(shap_res.values) == len(shap_rows), "a fold lacked a class; SHAP rows do not line up"
    shap_table = pd.DataFrame({
        "repertoire_id": shap_rows["repertoire_id"].to_numpy(),
        "study_name": shap_rows["study_name"].to_numpy(),
        "disease": shap_rows["disease"].to_numpy(),
        "ancestry": shap_rows["ancestry"].to_numpy(),
        "test_fold": shap_rows[CV_COLUMN].astype(int).to_numpy(),
    })
    for i, f in enumerate(feats):
        shap_table[f"shap:{f}"] = shap_res.values[:, i]
    shap_table["shap:other features"] = shap_res.others
    for i, f in enumerate(feats):
        shap_table[f"value:{f}"] = shap_res.data[:, i]
    shap_table.to_csv(OUT_DIR / f"{stem}_shap.tsv", sep="\t", index=False, float_format="%.6g")

    importance = shap_res.table.to_pandas()
    importance.insert(1, "block", importance["feature"].map(block))
    importance.to_csv(OUT_DIR / f"{stem}_shap_importance.tsv", sep="\t", index=False, float_format="%.6g")
    print(stem, shap_res.target, f"AUC {shap_res.auc:.3f}; other features summed:", shap_res.n_others)
    print(importance.head(10).to_string())


def main(dataset: Path):
    blocks = sorted({b for bs in FEATURE_SETS.values() for b in bs}, key=list(FEATURE_BLOCKS).index)
    reps = vf.load(dataset, locus=LOCUS, features=blocks)
    # Every feature set on the same repertoires: those with every block.
    exclude = list(reps.ids[~reps.present])
    md = reps.metadata.to_pandas()

    tables, shap_results = [], {}
    for name, bs in FEATURE_SETS.items():
        d = design(subset(reps, bs), exclude)
        base = d.baseline(cv_column=CV_COLUMN, min_class_size=10)
        print(name, f"{len(base.rows)} repertoires, {d.repertoires.X.shape[1]} features")
        print(base.table.filter(pl.col("variable") == "disease").select("class", "auc", "ap"))
        rows = md.iloc[base.rows]
        out = pd.DataFrame({
            "feature_set": name,
            "repertoire_id": rows["repertoire_id"].to_numpy(),
            "patient_id": rows["patient_id"].to_numpy(),
            "study_name": rows["study_name"].to_numpy(),
            "disease": rows["disease"].to_numpy(),
            "test_fold": rows[CV_COLUMN].astype(int).to_numpy(),
        })
        for (variable, cls), fit in base.fits.items():
            if variable == "disease":
                out[f"p_{cls}"] = fit.scores
        tables.append(out)
        for stem, (feature_set, target) in SHAP_RUNS.items():
            if name == feature_set:
                shap_results[stem] = (d.shap(base, target=target, top=SHAP_TOP), rows)

    OUT_DIR.mkdir(exist_ok=True)
    pd.concat(tables).round(4).to_csv(OUT_DIR / "oof_predictions.tsv", sep="\t", index=False)

    block = dict(zip(reps.feature_names, reps.block_of))
    for stem, (shap_res, shap_rows) in shap_results.items():
        write_shap(stem, shap_res, shap_rows, block)

    keep_ids = set(reps.ids[reps.present].tolist())
    curves = (
        reps.ds.get_result(ops.RarefactionReport.rarefaction_curves)
        .read()
        .filter(pl.col("repertoire_id").is_in(list(keep_ids)))
        .sort(["repertoire_id", "subsampling_depth"])
        .select(["repertoire_id", "subsampling_depth", "expected_richness", "type", "total_abundance"])
        .to_pandas()
    )
    curves.to_csv(OUT_DIR / f"rarefaction_curves_{LOCUS}.tsv.gz", sep="\t", index=False,
                  float_format="%.6g", compression="gzip")

    print("wrote", *(p.name for p in sorted(OUT_DIR.iterdir())))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
