"""Sequencing run of every Milighetti et al. specimen, for Supplementary Figure S9.

Neither the cohort files nor the SRA/ENA metadata of PRJNA718557 record a sequencing run, but the
FASTQ read names keep the Illumina header (instrument:run:flowcell:lane:...). This script reads the
start of each run's first FASTQ file from ENA, checks that all read names in it come from one
flowcell, and names the five flowcells "batch A" to "E" in sorted order. Subject and week come from
the SRA sample alias (HCW_<subject>_BL = week 0, HCW_<subject>_FUP<n> = week n).

Output: sequencing_runs.tsv in this directory. Needs network access to ENA.
"""
import io
import subprocess
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

PROJECT = "PRJNA718557"
OUT = Path(__file__).resolve().parent / "sequencing_runs.tsv"
FILEREPORT = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
    "&fields=run_accession,sample_alias,fastq_ftp&format=tsv&limit=0"
)
CHUNK_BYTES = 400_000


def read_names(fastq_url):
    """Read names in the first CHUNK_BYTES of a gzipped FASTQ file (fetched with curl)."""
    chunk = subprocess.run(
        ["curl", "-sf", "--retry", "8", "--retry-connrefused", "-m", "120", "-r", f"0-{CHUNK_BYTES - 1}", fastq_url],
        check=True, capture_output=True,
    ).stdout
    text = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(chunk).decode()
    lines = text.split("\n")[:-1]  # the last line may be cut off
    return [line for i, line in enumerate(lines) if i % 4 == 0]


def flowcell(fastq_url):
    """instrument:run:flowcell shared by all read names at the start of the file."""
    ids = {":".join(name.split()[1].split(":")[:3]) for name in read_names(fastq_url)}
    assert len(ids) == 1, (fastq_url, ids)
    return ids.pop()


with urllib.request.urlopen(FILEREPORT.format(PROJECT), timeout=120) as response:
    runs = pd.read_csv(io.BytesIO(response.read()), sep="\t", dtype=str)
urls = ["https://" + ftp.split(";")[0] for ftp in runs["fastq_ftp"]]
with ThreadPoolExecutor(4) as pool:
    runs["flowcell"] = list(pool.map(flowcell, urls))

alias = runs["sample_alias"].str.extract(r"^HCW_(\d+)_(BL|FUP(\d+))$")
assert alias[0].notna().all(), runs.loc[alias[0].isna(), "sample_alias"].tolist()
runs["subject_id"] = alias[0]
runs["week"] = alias[2].fillna(0).astype(int)

flowcells = sorted(runs["flowcell"].unique())
assert len(flowcells) == 5, flowcells
runs["batch"] = runs["flowcell"].map(dict(zip(flowcells, "ABCDE")))

runs = runs[["run_accession", "sample_alias", "subject_id", "week", "flowcell", "batch"]]
runs.sort_values(["batch", "subject_id", "week"]).to_csv(OUT, sep="\t", index=False)
print(runs.groupby(["batch", "flowcell"]).size().to_string())
