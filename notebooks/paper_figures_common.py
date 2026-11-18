"""Shared paths and cohort-metadata helpers for the Mal-ID paper figure notebooks.

Each notebook reads its inputs from the directory beside it that carries its own name
with `_files` appended, and writes its figures to `FIGURE_DIR`, so no notebook carries a
path of its own.

The Milighetti COVID-19 helpers below parse collection week and PCR status out of
the external-cohort metadata's `sample_name` field, which encodes them as
"..._week<N>_..._fromPCR_<label>_chain_..._PCR_<status>". The parsing -- and,
importantly, the HCW_0128 correction -- lives here rather than in each notebook so
every figure derives PCR status the same way.
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parent.parent
_NOTEBOOK_DIR = Path(__file__).resolve().parent
FIGURE_DIR = _REPO_ROOT / "figures"
# Figures are written in both formats, each in its own subdirectory.
PDF_DIR = FIGURE_DIR / "pdf"
PNG_DIR = FIGURE_DIR / "png"
for _d in (PDF_DIR, PNG_DIR):
    _d.mkdir(parents=True, exist_ok=True)


def figure_file(name, suffix: str) -> Path:
    """Where one figure file belongs: figures/pdf/<stem>.pdf or figures/png/<stem>.png.

    `name` may be a bare stem or a path with any suffix; only its stem is used, so the
    same call site can produce both formats.
    """
    suffix = suffix if suffix.startswith(".") else f".{suffix}"
    try:
        target = {".pdf": PDF_DIR, ".png": PNG_DIR}[suffix]
    except KeyError:
        raise ValueError(f"figures are written as .pdf or .png, not {suffix!r}") from None
    return target / f"{Path(name).stem}{suffix}"

def notebook_files_dir(notebook: str) -> Path:
    """The directory belonging to one notebook: `<notebook>_files` beside it."""
    return _NOTEBOOK_DIR / f"{notebook}_files"

# One directory per notebook; each notebook reads only from its own.
MAL_ID_VARIANCE_ANALYSIS_FILES = notebook_files_dir("mal_id_variance_analysis")
MAL_ID_EVAL_FILES = notebook_files_dir("mal_id_eval")
COVID19_EVAL_FILES = notebook_files_dir("covid19_eval")
LUPUS_EVAL_FILES = notebook_files_dir("lupus_eval")
T1D_EVAL_FILES = notebook_files_dir("t1d_eval")
BASELINE_MODELS_FILES = notebook_files_dir("baseline_models")
SHORTCUT_LEARNING_FILES = notebook_files_dir("shortcut_learning")

COHORT_METADATA_PATH = COVID19_EVAL_FILES / "cohort_metadata.tsv"


def rel(path) -> Path:
    """A path shown relative to the repository root.

    Printing absolute paths would bake the author's machine layout into the notebooks'
    committed output, so every path this repository prints goes through here.
    """
    path = Path(path)
    try:
        return path.relative_to(_REPO_ROOT)
    except ValueError:
        return path

# --- plot style -------------------------------------------------------------------
# Importing the Mal-ID package sets three matplotlib rcParams, and the figures in this
# repository were produced with those defaults in effect. They are reproduced here so the
# notebooks render identically without the package installed.
#
# fonttype 42 embeds TrueType rather than Type 3 fonts in PDF/PS output, which is what
# journals ask for, and does not affect layout -- so it is applied to every figure.
# font.size 12 (matplotlib's own default is 10) *does* change the size of any text that
# does not set its own size, so it is opt-in via use_malid_plot_style() and applies only
# to mal_id_eval.ipynb, whose figures were drawn with the Mal-ID package imported.
import matplotlib as _mpl

_mpl.rcParams["pdf.fonttype"] = 42
_mpl.rcParams["ps.fonttype"] = 42


def use_malid_plot_style():
    """Apply the rcParams that importing the Mal-ID package would have set."""
    _mpl.rcParams["font.size"] = 12
    _mpl.rcParams["pdf.fonttype"] = 42
    _mpl.rcParams["ps.fonttype"] = 42


STUDY_NAME = "milighetti_covid19"


def _parse_from_pcr(sample_name: str):
    m = re.search(r"fromPCR_([^_]+)_chain_.*_PCR_(positive|negative)", sample_name)
    return m.group(1), m.group(2)


def load_cohort_metadata() -> pd.DataFrame:
    """One row per specimen: specimen_label, week, from_pcr, pcr_status."""
    cohort_meta = pd.read_csv(
        COHORT_METADATA_PATH, sep="\t"
    )
    cohort_meta = cohort_meta[cohort_meta["study_name"] == STUDY_NAME].copy()

    parsed = cohort_meta["sample_name"].apply(_parse_from_pcr)
    cohort_meta["from_pcr"] = parsed.apply(lambda x: x[0])
    cohort_meta["pcr_status"] = parsed.apply(lambda x: x[1])

    # Manual correction for HCW_0128: per pcr_positive_timepoints.csv, this
    # subject's true first PCR-positive sample is FUP1 (week 1) — that specimen exists
    # in our data but is mislabeled PCR_negative in sample_name (which has FUP3/week 3
    # as the first positive). Recompute from_pcr/pcr_status relative to the corrected
    # week.
    mask = cohort_meta["sample_name"].str.contains("HCW_0128")
    offset = (
        cohort_meta.loc[mask, "sample_name"].str.extract(r"week(\d+)")[0].astype(int) - 1
    )
    cohort_meta.loc[mask, "pcr_status"] = np.where(offset >= 0, "positive", "negative")
    cohort_meta.loc[mask, "from_pcr"] = [
        f"p{o:02d}" if o >= 0 else f"m{-o:02d}" for o in offset
    ]

    cohort_meta["week"] = (
        cohort_meta["sample_name"].str.extract(r"week(\d+)")[0].astype(int)
    )
    return cohort_meta[["specimen_label", "week", "from_pcr", "pcr_status"]]


def signed_pcr_offset(v):
    """"m02" -> -2, "p00" -> 0; "NA" (never positive) has no reference point."""
    return None if v == "NA" else (-int(v[1:]) if v[0] == "m" else int(v[1:]))


def add_ever_positive(df: pd.DataFrame, subject_col: str = "participant_label"):
    """Add `_ever_positive`: did this subject ever test PCR-positive?

    This is the per-subject converter signal — the complete one, derived from the
    dataset's own pcr_status. It is deliberately distinct from the sparser
    per-visit "positive test result at this exact visit" signal that
    pcr_positive_timepoints.csv provides.
    """
    df = df.copy()
    df["_ever_positive"] = df.groupby(subject_col)["pcr_status"].transform(
        lambda s: (s == "positive").any()
    )
    return df


def timepoint_label(week: int) -> str:
    """BL / FU1..FU5 / FU12-15.

    Weeks present in this cohort are 0-5 and 12-15. Weeks 12-15 are a single late
    follow-up visit that different subjects made in different weeks, so they collapse
    into one bucket (as they do in the COVID-19 trajectory figures). Week 5 is a
    lone specimen from one subject; it keeps its own label rather than being quietly
    folded into FU4, which would misplace it in time.
    """
    if week == 0:
        return "BL"
    if week >= 12:
        return "FU12-15"
    return f"FU{int(week)}"


TIMEPOINT_ORDER = ["BL", "FU1", "FU2", "FU3", "FU4", "FU5", "FU12-15"]
