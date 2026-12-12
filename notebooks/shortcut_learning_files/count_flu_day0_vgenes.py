"""V gene counts of the 37 influenza day-0 (pre-vaccination) specimens, the extra healthy controls of Figure 3D.

Mal-ID uses only day 7 of the Flu vaccine UPenn 2021 batch. The day-0 specimens of the same 37 participants
are in the participants' public AIRR files but not in Mal-ID's selection (metadata.tsv), and the AIRR files
do not name time points. They are listed in `flu_day0_specimens.tsv` (beside this script): the specimens
with disease subtype "Influenza vaccine 2021 - day 0" in Mal-ID's participant-specimen map (data release
data_v_20231027), each with its participant's day-7 specimen and that specimen's test fold
(`malid_test_folds.tsv`). They come from the same sequencing runs as day 7 (BCR M433+M435, TCR M444).

Counted as Figure 2's matrices (`../mal_id_variance_analysis_files/count_vgenes.py`): the rows of the
specimen selected by `../malid_airr_selection.py` (productive; BCR isotypes IgG, IgA, IgD, IgM; no run filter
applies outside the HIV cohort), one row per clone (specimen, `clone_id`), counted per V gene (first V call,
without its allele).

Output, in this directory: flu_day0_{bcr,tcr}_vgene_counts.csv (clones per V gene, one row per specimen)

Run from anywhere (a few minutes):
    python notebooks/shortcut_learning_files/count_flu_day0_vgenes.py [--workers 4] [--data-dir DIR]
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from malid_airr_selection import LOCI, malid_data_dir  # noqa: E402

sys.path.insert(0, str(HERE.parent / "mal_id_variance_analysis_files"))
from count_vgenes import count_participant  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data-dir", help="directory holding Mal-ID's metadata.tsv and airr_format/")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    data_dir = malid_data_dir(args.data_dir)
    day0 = pd.read_csv(HERE / "flu_day0_specimens.tsv", sep="\t")
    jobs = [(p, frozenset([s]), False) for p, s in zip(day0["participant_label"], day0["specimen_label"])]

    for locus in LOCI:
        with ProcessPoolExecutor(args.workers) as pool:
            parts = list(pool.map(partial(count_participant, data_dir=data_dir, locus=locus), jobs))
        counts = (pd.concat(parts)
                  .pivot_table(index="repertoire_id", columns="v_gene", values="n_clones", aggfunc="sum", fill_value=0)
                  .sort_index().sort_index(axis=1))
        counts.columns.name = None
        assert set(counts.index) == set(day0["specimen_label"]), f"{locus}: day-0 specimens without selected rows"
        counts.to_csv(HERE / f"flu_day0_{locus.lower()}_vgene_counts.csv")
        print(f"{locus}: {counts.shape[0]} specimens x {counts.shape[1]} V genes, {counts.to_numpy().sum():,} clones",
              flush=True)


if __name__ == "__main__":
    main()
