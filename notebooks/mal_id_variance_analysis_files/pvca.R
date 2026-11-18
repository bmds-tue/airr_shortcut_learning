#!/usr/bin/env Rscript
#
# Principal variance component analysis (PVCA) of V gene usage -- Figure 2A.
#
# PVCA fits a linear mixed model with crossed random effects per principal component,
# which needs lme4 -- hence R. Figure 2A compares five nested models, each fit with a
# different set of metadata variables:
#
#     disease                        disease
#     demographics                   sex, ancestry, age
#     batch                          batch
#     demographics_batch             sex, ancestry, age, batch
#     disease_demographics_batch     all of the above
#
# The script reads its inputs from, and writes one result per model and locus to, its own
# directory, mal_id_variance_analysis_files/ (pvca_{bcr,tcr}_<model>.csv), and
# mal_id_variance_analysis.ipynb reads those cached results when drawing the figure, so
# the figure can be regenerated without R.
#
# Requirements: R with lme4 and the PVCA implementation of Lee et al.:
#
#     install.packages("lme4")
#     remotes::install_github("dleelab/pvca")   # commit 15b0cb8
#
# Usage (from anywhere; paths are resolved relative to this file):
#
#     Rscript notebooks/mal_id_variance_analysis_files/pvca.R
#
# The input matrices are the same standardized V gene count matrices the PCA in
# Figure 2B uses, restricted to the specimens with complete metadata.

library(lme4)   # attached, not merely installed: pvca::PVCA calls VarCorr() unqualified
library(pvca)

# The data directory is the one holding this script, resolved from the script's path rather
# than the working directory, so the script runs the same from anywhere.
.script_path <- sub("^--file=", "",
                    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
data_dir <- dirname(normalizePath(.script_path))
if (!dir.exists(data_dir)) {
  stop("input directory not found: ", data_dir)
}

DEMOGRAPHICS <- c("sex", "ancestry", "age_quant")
MODELS <- list(
  disease = "disease",
  demographics = DEMOGRAPHICS,
  batch = "batch",
  demographics_batch = c(DEMOGRAPHICS, "batch"),
  disease_demographics_batch = c("disease", DEMOGRAPHICS, "batch")
)

read_metadata <- function() {
  meta <- read.table(file.path(data_dir, "specimen_metadata.tsv"),
                     sep = "\t", header = TRUE)
  # "batch" is the study each specimen came from, as shared by Zaslavsky et al.
  meta$batch <- meta$study_name
  rownames(meta) <- meta$specimen_label
  # Age enters the model discretized into 10-year intervals, like the other
  # predictors: as a continuous covariate it could not be a random effect.
  meta$age_quant <- as.character(cut(
    meta$age,
    breaks = c(-Inf, 10, 20, 30, 40, 50, 60, 70, Inf), right = FALSE,
    labels = c("0-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70+")
  ))
  meta <- meta[, c("disease", "batch", "sex", "ancestry", "age_quant")]
  # read.table keeps a blank sex or ancestry as an empty string rather than NA, which a
  # model would treat as a category of its own. Blanks cluster in a few batches, so in a
  # model without batch that category would stand in for batch. Count them as missing.
  meta[meta == ""] <- NA
  meta
}

run_pvca <- function(locus) {
  meta <- read_metadata()
  counts <- read.table(file.path(data_dir, paste0(locus, "_vgene_counts_scaled.csv")),
                       sep = ",", header = TRUE, row.names = 1)

  # Keep the specimens that have complete metadata, so that every model is fit on the
  # same specimens. The TCR matrix does not cover all of them, so subsetting by metadata
  # row name introduces all-NA rows; drop those.
  meta <- meta[complete.cases(meta), ]
  counts <- counts[rownames(meta), ]
  counts <- counts[rowSums(is.na(counts)) != ncol(counts), ]
  meta <- meta[rownames(counts), ]
  cat(locus, ":", nrow(counts), "specimens with complete metadata x",
      ncol(counts), "V genes\n")

  for (model in names(MODELS)) {
    # threshold = 0.6: use as many leading PCs as explain 60% of the variance.
    # inter = FALSE: main effects only, no pairwise interactions.
    pvca_vec <- pvca::PVCA(meta = meta[, MODELS[[model]], drop = FALSE],
                           counts = t(counts), threshold = 0.6, inter = FALSE)
    df <- data.frame(variable = names(pvca_vec), value = unname(pvca_vec))
    df <- df[order(df$value), ]
    cat("\n", model, "\n")
    print(df, row.names = FALSE)
    write.csv(df, file.path(data_dir, sprintf("pvca_%s_%s.csv", locus, model)),
              row.names = FALSE)
  }
}

run_pvca("bcr")
run_pvca("tcr")
