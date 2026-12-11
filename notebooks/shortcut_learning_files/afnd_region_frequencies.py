"""The AFND reference frequencies behind Supplementary Figure S4C, for the HIV forest's top HLA features.

Supplementary Figure S4 shows the HLA alleles the HIV forest on HLA carriage leans on. To show that those
alleles track ancestry rather than HIV, each one is given its carrier frequency in the Allele Frequency
Net Database's (AFND) world regions Europe and Sub-Saharan Africa, the two that separate the HIV batch
(mostly of African ancestry) from the rest of the Mal-ID data, and in North Africa, AFND's other African
region, which the figure does not draw.

The frequencies come from AFND's public API (https://www.allelefrequencies.net/api/hla/allele-frequencies/search,
documented at https://www.allelefrequencies.net/api-documentation/). Per region, a population counts when
it reports the allele with at least MIN_SAMPLE typed individuals. The allele frequency is the
sample-size-weighted mean of AFND's `geneFrequency` over those populations; the carrier frequency follows
under Hardy-Weinberg as 1 - (1 - f)^2, which is what an HLA caller predicts. The interquartile range is
taken unweighted over the populations, as a measure of spread rather than of uncertainty.

HLA2TCR's DP and DQ features are heterodimers, named for both chains ("DP-01:03+04:01"). AFND types each
chain separately and its DPA1 coverage is thin, so each chain gets its own row rather than a frequency for
the pair. Only allele and region names are sent to the API.

Input: the top features of hla_carriage_hiv_shap_importance.tsv (repertoire_property_forests.py).
Output: afnd_region_frequencies.tsv, one row per feature, chain and region.

Run from anywhere (needs internet access):
    python notebooks/shortcut_learning_files/afnd_region_frequencies.py
"""
import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
API = "https://www.allelefrequencies.net/api/hla/allele-frequencies/search"
# Europe and Sub-Saharan Africa are the two the figure draws; North Africa is cached beside them, as AFND
# keeps it separate and it is the other African region with usable coverage.
REGIONS = ["Europe", "Sub-Saharan Africa", "North Africa"]
MIN_SAMPLE = 50  # individuals typed
TOP = 10  # the features Supplementary Figure S4 draws


def chains(feature):
    """HLA2TCR feature name -> [(gene, AFND allele)], one per chain."""
    locus, alleles = feature.split("-", 1)
    if locus in ("DP", "DQ"):
        a, b = alleles.split("+")
        return [(f"{locus}A1", f"{locus}A1*{a}"), (f"{locus}B1", f"{locus}B1*{b}")]
    gene = "DRB1" if locus == "DR" else locus
    return [(gene, f"{gene}*{alleles}")]


def fetch(allele, region):
    """Every AFND record of one allele in one region, page by page."""
    records, page = [], 1
    while True:
        query = urllib.parse.urlencode({"allele": allele, "geographicalRegion": region, "currentPage": page})
        with urllib.request.urlopen(f"{API}?{query}", timeout=60) as response:
            result = json.load(response)
        records += result["content"]
        if page >= result["totalPages"] or not result["content"]:
            return records
        page += 1
        time.sleep(0.3)


def summarise(records, allele):
    rows = [r for r in records if r["allele"] == allele and r["geneFrequency"] is not None
            and (r["sampleSize"] or 0) >= MIN_SAMPLE]
    if not rows:
        return {"populations": 0}
    f = np.array([r["geneFrequency"] for r in rows], float)
    n = np.array([r["sampleSize"] for r in rows], float)
    af = float(np.average(f, weights=n))
    return {"populations": len(rows), "allele_frequency": af, "carrier_frequency": 1 - (1 - af) ** 2,
            "allele_frequency_q25": float(np.percentile(f, 25)), "allele_frequency_q75": float(np.percentile(f, 75))}


def main():
    features = pd.read_csv(HERE / "hla_carriage_hiv_shap_importance.tsv", sep="\t")["feature"].head(TOP)
    rows = []
    for feature in features:
        for gene, allele in chains(feature):
            for region in REGIONS:
                rows.append({"feature": feature, "gene": gene, "allele": allele, "region": region,
                             **summarise(fetch(allele, region), allele)})
            print(feature, allele, flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(HERE / "afnd_region_frequencies.tsv", sep="\t", index=False, float_format="%.5g")
    print(out.pivot_table(index="allele", columns="region", values="carrier_frequency").round(3))


if __name__ == "__main__":
    main()
