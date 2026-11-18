"""The AFND reference frequencies behind Supplementary Figure S4, for two regions.

Supplementary Figure S4 shows the HLA alleles the HIV forest leans on. To show that those
alleles track ancestry rather than HIV, each one is given its frequency in the Allele
Frequency Net Database's (AFND) world regions Europe and Sub-Saharan Africa, the two that separate
the HIV batch (mostly of African ancestry) from the rest of the Mal-ID data, and in North Africa,
AFND's other African region, which the figure does not draw.

Per region, a population counts when it was typed for the allele with at least MIN_SAMPLE
individuals. The allele frequency is the sample-size-weighted mean of AFND's `alleles_over_2n`
over those populations; the carrier frequency follows under Hardy-Weinberg as 1 - (1 - f)^2,
which is what an HLA caller predicts. The interquartile range is taken unweighted over the
populations, as a measure of spread rather than of uncertainty.

HLA2TCR's DP and DQ features are heterodimers, named for both chains ("DP-01:03+04:01"). AFND
types each chain separately and its DPA1 coverage is thin (33 populations overall, against 216
for DPB1), so each chain is given its own row rather than a frequency for the pair.

Inputs: the AFND reference directory of the ethnicity_inference project, given as the first
argument, which must hold
  afnd.tsv              AFND allele frequencies per population (gene, allele, population, n, ...)
  populations.json      each AFND population's region
  region_freqs_map.json each HLA2TCR feature's AFND allele(s)
and the features of shortcut_learning_files/hiv_hla_shap_importance.tsv.
Output: shortcut_learning_files/afnd_region_frequencies.tsv, one row per feature, chain and region.

Run from anywhere:
    python notebooks/shortcut_learning_files/afnd_region_frequencies.py /path/to/ethnicity_inference/afnd
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE
# Europe and Sub-Saharan Africa are the two the figure draws; North Africa is cached beside them, as AFND
# keeps it separate and it is the other African region with usable coverage.
REGIONS = ["Europe", "Sub-Saharan Africa", "North Africa"]
MIN_SAMPLE = 50  # individuals typed, as in the ethnicity_inference reference panel


def feature_chains(feature, mapping):
    """The AFND allele(s) of one HLA2TCR feature: one, or one per chain of a heterodimer."""
    for part in ("simple", "hetero"):
        if feature in mapping[part]:
            entry = mapping[part][feature]
            return [tuple(entry)] if part == "simple" else [tuple(c) for c in entry]
    raise KeyError(f"{feature!r} is not in region_freqs_map.json")


def main(afnd_dir: Path):
    mapping = json.loads((afnd_dir / "region_freqs_map.json").read_text())
    regions = {p["population"]: p["region"] for p in json.loads((afnd_dir / "populations.json").read_text())}

    afnd = pd.read_csv(afnd_dir / "afnd.tsv", sep="\t", dtype=str)
    for column in ("alleles_over_2n", "n"):  # AFND writes thousands separators
        afnd[column] = pd.to_numeric(afnd[column].str.replace(",", ""), errors="coerce")
    afnd["region"] = afnd["population"].map(regions)
    afnd = afnd[afnd["region"].isin(REGIONS) & (afnd["n"] >= MIN_SAMPLE) & afnd["alleles_over_2n"].notna()]

    features = pd.read_csv(DATA_DIR / "hiv_hla_shap_importance.tsv", sep="\t")["feature"]
    rows = []
    for feature in features:
        for gene, allele in feature_chains(feature, mapping):
            for region in REGIONS:
                here = afnd[(afnd["allele"] == allele) & (afnd["region"] == region)]
                f = (np.average(here["alleles_over_2n"], weights=here["n"]) if len(here) else np.nan)
                rows.append({
                    "feature": feature, "gene": gene, "allele": allele, "region": region,
                    "populations": len(here),
                    "allele_frequency": f,
                    "carrier_frequency": 1 - (1 - f) ** 2,  # Hardy-Weinberg
                    "allele_frequency_q25": here["alleles_over_2n"].quantile(0.25) if len(here) else np.nan,
                    "allele_frequency_q75": here["alleles_over_2n"].quantile(0.75) if len(here) else np.nan,
                })
    table = pd.DataFrame(rows)
    out = DATA_DIR / "afnd_region_frequencies.tsv"
    table.to_csv(out, sep="\t", index=False, float_format="%.5g")
    print(table.to_string(index=False))
    print("wrote", out.name)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
