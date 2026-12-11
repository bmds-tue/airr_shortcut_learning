"""Mal-ID's selection of samples, sequencing runs and isotypes, applied to its public AIRR files.

Zaslavsky et al. share their sequence data on Synapse (project syn61987835) as one AIRR file per
participant and locus, `airr_format/{BCR,TCR}/part_table_<participant>.tsv.gz`, with
`metadata.tsv` beside it. A participant's file holds every sample and sequencing run of that
participant, including samples, runs and libraries that Mal-ID does not use. This module selects
the rows Mal-ID's models were trained and evaluated on, and nothing more:

- samples: the specimens Mal-ID selected for the locus (`metadata.tsv`, `available_gene_loci`;
  616 BCR and 550 TCR specimens);
- sequencing runs: for participants of the HIV cohort only the runs Mal-ID's ETL allows
  (`malid/etl.py`, `allowed_hiv_runs`), which drops older runs and TCRB run M145; the run is the
  `sequence_id` prefix before "|". Mal-ID filters runs for no other cohort;
- isotypes (BCR only): IgG, IgA, IgD and IgM, Mal-ID's isotype groups (`helpers.isotype_groups_kept`),
  which drops the gDNA libraries (no `c_call`), IgE and reads without an isotype call;
- productive rearrangements only (`productive == "t"`), as in Mal-ID's ETL.

Sequence-level quality control and the merging of reads into clones or clonotypes are left to the
analyses that use the rows (clone IDs for the V gene counts, tcrio/vAIRRify for the TCR repertoires).

The data directory defaults to `data/mal_id/` at the repository root (holding `metadata.tsv` and
`airr_format/`); set the environment variable MALID_DATA_DIR or pass a path to use another one.
"""
import os
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MALID_DATA_DIR = REPO_ROOT / "data" / "mal_id"
LOCI = ("BCR", "TCR")
# malid/etl.py, allowed_hiv_runs: the sequencing runs kept for participants of the HIV cohort.
ALLOWED_HIV_RUNS = ("M111", "M112", "M113", "M114", "M124", "M125", "M132")
HIV_COHORT = "HIV"  # study_name of the HIV cohort, whose participants get the run filter
# Mal-ID's BCR isotype groups IGHG, IGHA and IGHD-M, as prefixes of the first c_call.
BCR_ISOTYPES = ("IGHG", "IGHA", "IGHD", "IGHM")
CHUNK_ROWS = 2_000_000


def malid_data_dir(path=None) -> Path:
    """The directory holding Mal-ID's `metadata.tsv` and `airr_format/`."""
    path = Path(path or os.environ.get("MALID_DATA_DIR") or DEFAULT_MALID_DATA_DIR)
    missing = [p for p in (path / "metadata.tsv", path / "airr_format") if not p.exists()]
    if missing:
        raise FileNotFoundError(
            f"Mal-ID data not found: {', '.join(map(str, missing))}. Download metadata.tsv and airr_format/ "
            f"from Synapse (syn61987835) into {path}, or set MALID_DATA_DIR.")
    return path


def load_metadata(data_dir: Path) -> pd.DataFrame:
    """Mal-ID's specimen metadata: one row per selected specimen, with its loci and test fold."""
    return pd.read_csv(Path(data_dir) / "metadata.tsv", sep="\t")


def selected_specimens(metadata: pd.DataFrame, locus: str) -> pd.DataFrame:
    """The specimens Mal-ID selected for one locus."""
    assert locus in LOCI, locus
    return metadata[metadata["available_gene_loci"].str.contains(locus)]


def participant_selections(metadata: pd.DataFrame, locus: str):
    """One (participant, selected specimens, HIV cohort?) per participant with a selected specimen."""
    selected = selected_specimens(metadata, locus)
    return [(participant, frozenset(group["specimen_label"]), bool((group["study_name"] == HIV_COHORT).any()))
            for participant, group in selected.groupby("participant_label")]


def airr_file(data_dir: Path, locus: str, participant: str) -> Path:
    return Path(data_dir) / "airr_format" / locus / f"part_table_{participant}.tsv.gz"


def read_selected(data_dir: Path, locus: str, participant: str, specimens, hiv_cohort: bool,
                  columns) -> pd.DataFrame:
    """The rows of one participant's AIRR file that Mal-ID selects, with `columns` and `run`.

    Every value is read as a string, as written in the file (empty fields as "").
    """
    needed = {"sequence_id", "repertoire_id", "productive"} | ({"c_call"} if locus == "BCR" else set())
    usecols = list(dict.fromkeys(["repertoire_id", *columns, *sorted(needed - set(columns))]))
    parts = []
    for chunk in pd.read_csv(airr_file(data_dir, locus, participant), sep="\t", usecols=usecols, dtype=str,
                             keep_default_na=False, chunksize=CHUNK_ROWS):
        chunk = chunk[chunk["repertoire_id"].isin(specimens) & (chunk["productive"] == "t")]
        run = chunk["sequence_id"].str.split("|", n=1).str[0]
        if hiv_cohort:
            keep = run.isin(ALLOWED_HIV_RUNS)
            chunk, run = chunk[keep], run[keep]
        if locus == "BCR":
            keep = chunk["c_call"].str.split(",").str[0].str.startswith(BCR_ISOTYPES)
            chunk, run = chunk[keep], run[keep]
        parts.append(chunk[["repertoire_id", *[c for c in columns if c != "repertoire_id"]]].assign(run=run))
    return pd.concat(parts, ignore_index=True)
