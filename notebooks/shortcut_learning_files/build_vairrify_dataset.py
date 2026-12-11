"""The tcrio dataset behind Figure 3 and Supplementary Figures S2-S4: Mal-ID's TCR repertoires, from the AIRR files.

1. Selection. From Mal-ID's public TCR AIRR files, the rows Mal-ID selects (`../malid_airr_selection.py`:
   its 550 TCR specimens, the sequencing runs it keeps for the HIV cohort, productive rearrangements) are
   written unchanged, one Parquet file per specimen, with the columns tcrio's reader for this export needs.
   Each specimen's reads per sequencing run are cached in `tcr_sequencing_runs.tsv` (Supplementary Figure
   S3 splits the HIV batch by run).
2. Ingest. tcrio reads them with its reader for Mal-ID's Synapse export (`SynapseReader`: junction from
   the last FR3 codon, the CDR3 and the first FR4 codon; one read per row), filters them with its default
   TRB filters and merges the reads into clonotypes. One repertoire per specimen, as Mal-ID scores them:
   the 548 specimens Mal-ID's TCR models scored (`malid_prediction_scores_TCR.tsv`; Mal-ID selected two
   more, M64-082 and M64-084, but has no TCR predictions for them), each with the test fold Mal-ID's models
   used and Mal-ID's abstention flag. Patient metadata (age, sex, ancestry) from Mal-ID's `metadata.tsv`.

Output: <work dir>/processed/malid (the tcrio dataset that repertoire_property_forests.py reads) and
<work dir>/airr/ (the selected rows, ~1 GB). The work directory defaults to data/vairrify/ at the
repository root. Needs the Mal-ID data (see ../malid_airr_selection.py) and the vAIRRify environment (tcrio).

Run from anywhere:
    python notebooks/shortcut_learning_files/build_vairrify_dataset.py --workers 8 [--data-dir DIR] [--work-dir DIR]
"""
import argparse
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import pandas as pd
import polars as pl
from tcr_io import operations as ops
from tcr_io.ingestion import DatasetIngester
from tcr_io.mappers import RegexMapper
from tcr_io.readers import SynapseReader

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from malid_airr_selection import REPO_ROOT, load_metadata, malid_data_dir, participant_selections, read_selected  # noqa: E402

DEFAULT_WORK_DIR = REPO_ROOT / "data" / "vairrify"
LOCUS = "TCR"
# The columns of the AIRR export that tcrio's SynapseReader reads.
READER_COLUMNS = ["cdr3", "cdr3_aa", "v_call", "j_call", "fwr3", "fwr3_aa", "fwr4", "fwr4_aa"]
CV_COLUMN = "malid_cross_validation_fold_id_when_in_test_set"
FILE_PATTERN = r"^(BFI-\d+)__(.+)\.parquet$"  # <participant>__<specimen>.parquet


def export_participant(job, data_dir, airr_dir):
    """Write each selected specimen's rows; return its reads per sequencing run."""
    participant, specimens, hiv_cohort = job
    rows = read_selected(data_dir, LOCUS, participant, specimens, hiv_cohort, READER_COLUMNS)
    for specimen, group in rows.groupby("repertoire_id"):
        # Empty fields as nulls, so tcrio's null filters see them.
        group[READER_COLUMNS].replace("", None).to_parquet(airr_dir / f"{participant}__{specimen}.parquet", index=False)
    return rows.groupby(["repertoire_id", "run"]).size().rename("reads").reset_index() \
        .rename(columns={"repertoire_id": "specimen_label"}).assign(participant_label=participant)


def export(data_dir, metadata, airr_dir, workers):
    if airr_dir.exists():
        shutil.rmtree(airr_dir)
    airr_dir.mkdir(parents=True)
    jobs = participant_selections(metadata, LOCUS)
    with ProcessPoolExecutor(workers) as pool:
        runs = pd.concat(pool.map(partial(export_participant, data_dir=data_dir, airr_dir=airr_dir), jobs))
    expected = {s for _, specimens, _ in jobs for s in specimens}
    assert set(runs["specimen_label"]) == expected, f"specimens without rows: {expected - set(runs['specimen_label'])}"
    runs = runs[["participant_label", "specimen_label", "run", "reads"]].sort_values(["specimen_label", "run"])
    runs.to_csv(HERE / "tcr_sequencing_runs.tsv", sep="\t", index=False)
    print(f"exported {len(expected)} specimens of {len(jobs)} participants, {runs['reads'].sum():,} reads", flush=True)


def ingest(metadata, airr_dir, work_dir):
    scored = pd.read_csv(HERE / "malid_prediction_scores_TCR.tsv", sep="\t")[
        ["participant_label", "specimen_label", "study_name", "disease", "fold_id", "abstained"]]
    assert (scored.groupby("participant_label")["fold_id"].nunique() == 1).all(), "a participant in two folds"
    patients = metadata.groupby("participant_label")[["age", "sex", "ancestry"]].first().reset_index()
    patients = patients[patients["participant_label"].isin(scored["participant_label"])]

    # Only the specimens Mal-ID's TCR models scored, linked into a directory of their own.
    inputs = work_dir / "airr_scored"
    if inputs.exists():
        shutil.rmtree(inputs)
    inputs.mkdir()
    for participant, specimen in scored[["participant_label", "specimen_label"]].itertuples(index=False):
        (inputs / f"{participant}__{specimen}.parquet").symlink_to(airr_dir / f"{participant}__{specimen}.parquet")

    ingester = DatasetIngester(db_dir=work_dir / "processed", db_name="malid", reader=SynapseReader(),
                               repertoire_mapper=RegexMapper(FILE_PATTERN, group=2),
                               patient_mapper=RegexMapper(FILE_PATTERN, group=1), allow_overwrite=True)
    ds = ingester.run(inputs)
    # mode="replace": metadata of an earlier ingest into the same directory must not survive.
    ds.metadata.set_patient(pl.from_pandas(patients).rename({"participant_label": "patient_id"}), mode="replace")
    ds.metadata.set_repertoire(
        pl.from_pandas(scored).rename({"specimen_label": "repertoire_id", "fold_id": CV_COLUMN,
                                       "abstained": "malid_abstained"}).with_columns(pl.col(CV_COLUMN).cast(pl.Int64)),
        mode="replace")
    ds.run_operation(ops.FilteringReport())
    print(ds.select_locus("TRB").get_result(ops.FilteringReport.filter_reason_totals).read())
    meta = ds.full_repertoire_meta
    assert meta.height == len(scored) and meta[CV_COLUMN].null_count() == 0 and meta["disease"].null_count() == 0, \
        "repertoire metadata incomplete"
    print(f"ingested {meta.height} repertoires of {meta['patient_id'].n_unique()} participants into "
          f"{work_dir / 'processed' / 'malid'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data-dir", help="directory holding Mal-ID's metadata.tsv and airr_format/")
    parser.add_argument("--work-dir", type=Path, default=DEFAULT_WORK_DIR)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--skip-export", action="store_true", help="ingest an earlier export again")
    args = parser.parse_args()
    data_dir = malid_data_dir(args.data_dir)
    metadata = load_metadata(data_dir)
    work_dir = args.work_dir.resolve()
    airr_dir = work_dir / "airr"
    if not args.skip_export:
        export(data_dir, metadata, airr_dir, args.workers)
    ingest(metadata, airr_dir, work_dir)


if __name__ == "__main__":
    main()
