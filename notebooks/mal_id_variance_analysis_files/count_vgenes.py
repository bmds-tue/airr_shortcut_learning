"""V gene count matrices behind Figure 2 (and the healthy-control forests of Figure 3D), from the AIRR files.

For each locus (BCR heavy chain, TCR beta chain), the rows Mal-ID selects from its public AIRR files
(`../malid_airr_selection.py`: Mal-ID's specimens, sequencing runs and, for BCR, isotypes; productive
rearrangements) are reduced to one row per clone, i.e. per (specimen, `clone_id`), and counted per V gene
(the first V call, without its allele). Specimens are kept apart, so no specimen loses clones to another
specimen of the same participant.

Outputs, in this directory:
  {bcr,tcr}_vgene_counts.csv         clones per V gene, one row per specimen (with the influenza day-0
                                     counts, the input of ../shortcut_learning_files/healthy_control_forests.py)
  {bcr,tcr}_vgene_counts_scaled.csv  the same, log1p-transformed, L2-normalized per specimen and
                                     standardized per V gene: the input of the PCA and PVCA of Figure 2

Needs the Mal-ID data (see ../malid_airr_selection.py); reads ~47 GB of gzipped AIRR files, so give it
several workers (~1.5 h with 20 workers, mostly BCR; each worker holds one participant's selected rows, at most ~10 GB).

Run from anywhere:
    python notebooks/mal_id_variance_analysis_files/count_vgenes.py --workers 20 [--data-dir DIR]
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import Normalizer, StandardScaler

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from malid_airr_selection import LOCI, load_metadata, malid_data_dir, participant_selections, read_selected  # noqa: E402


def count_participant(job, data_dir, locus):
    """Clones per (specimen, V gene) of one participant."""
    participant, specimens, hiv_cohort = job
    rows = read_selected(data_dir, locus, participant, specimens, hiv_cohort, ["clone_id", "v_call"])
    clones = rows.drop_duplicates(["repertoire_id", "clone_id"])
    v_gene = clones["v_call"].str.split(",").str[0].str.split("*").str[0]
    return clones.groupby(["repertoire_id", v_gene.rename("v_gene")]).size().rename("n_clones").reset_index()


def scale(counts: pd.DataFrame) -> pd.DataFrame:
    """log1p, then L2 normalization per specimen, then standardization per V gene."""
    x = StandardScaler().fit_transform(Normalizer(norm="l2").fit_transform(np.log1p(counts.to_numpy())))
    return pd.DataFrame(x, index=counts.index, columns=counts.columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data-dir", help="directory holding Mal-ID's metadata.tsv and airr_format/")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--loci", nargs="+", default=list(LOCI), choices=LOCI)
    args = parser.parse_args()
    data_dir = malid_data_dir(args.data_dir)
    metadata = load_metadata(data_dir)

    for locus in args.loci:
        jobs = participant_selections(metadata, locus)
        # Largest files first, so the slowest participants do not start last.
        jobs.sort(key=lambda job: -(data_dir / "airr_format" / locus / f"part_table_{job[0]}.tsv.gz").stat().st_size)
        with ProcessPoolExecutor(args.workers) as pool:
            parts = list(pool.map(partial(count_participant, data_dir=data_dir, locus=locus), jobs))
        counts = (pd.concat(parts)
                  .pivot_table(index="repertoire_id", columns="v_gene", values="n_clones", aggfunc="sum", fill_value=0)
                  .sort_index().sort_index(axis=1))
        counts.columns.name = None
        expected = {s for _, specimens, _ in jobs for s in specimens}
        assert set(counts.index) == expected, f"{locus}: specimens without selected rows: {expected - set(counts.index)}"
        counts.to_csv(HERE / f"{locus.lower()}_vgene_counts.csv")
        scale(counts).to_csv(HERE / f"{locus.lower()}_vgene_counts_scaled.csv")
        print(f"{locus}: {counts.shape[0]} specimens x {counts.shape[1]} V genes, {counts.to_numpy().sum():,} clones",
              flush=True)


if __name__ == "__main__":
    main()
