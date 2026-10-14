#!/usr/bin/env Rscript
#
# Principal variance component analysis (PVCA) of V gene usage -- Figure 2A.
#
# PVCA fits a linear mixed model with crossed random effects per principal component,
# which needs lme4 -- hence R. The script writes its results to
# mal_id_variance_analysis_data/pvca_{bcr,tcr}.csv, and mal_id_variance_analysis.ipynb
# reads those cached results when drawing the figure, so the figure can be regenerated
# without R.
#
# Requirements: R with lme4 and the PVCA implementation of Lee et al.:
#
#     install.packages("lme4")
#     remotes::install_github("dleelab/pvca")   # commit 15b0cb8
#
# Usage (from anywhere; paths are resolved relative to this file):
#
#     Rscript notebooks/pvca.R
#
# The input matrices are the same standardized V gene count matrices the PCA in
# Figure 2B uses, restricted to the specimens that have metadata.

library(lme4)   # attached, not merely installed: pvca::PVCA calls VarCorr() unqualified
library(pvca)

# Resolve the data directory relative to this script rather than the working directory,
# so the script runs the same from the repository root and from notebooks/.
.script_path <- sub("^--file=", "",
                    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])
data_dir <- file.path(dirname(normalizePath(.script_path)), "mal_id_variance_analysis_data")
if (!dir.exists(data_dir)) {
  stop("input directory not found: ", data_dir)
}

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
  meta[, c("disease", "batch", "sex", "ancestry", "age_quant")]
}

run_pvca <- function(counts_file, out_file) {
  meta <- read_metadata()
  counts <- read.table(file.path(data_dir, counts_file),
                       sep = ",", header = TRUE, row.names = 1)

  # Keep the specimens that have metadata. The TCR matrix does not cover all of
  # them, so subsetting by metadata row name introduces all-NA rows; drop those.
  counts <- counts[rownames(meta), ]
  counts <- counts[rowSums(is.na(counts)) != ncol(counts), ]
  meta <- meta[rownames(counts), ]
  cat(counts_file, ":", nrow(counts), "specimens x", ncol(counts), "V genes\n")

  # threshold = 0.6: use as many leading PCs as explain 60% of the variance.
  # inter = FALSE: main effects only, no pairwise interactions.
  pvca_vec <- pvca::PVCA(meta = meta, counts = t(counts),
                         threshold = 0.6, inter = FALSE)

  df <- data.frame(variable = names(pvca_vec), value = unname(pvca_vec))
  df <- df[order(df$value), ]
  print(df)
  write.csv(df, file.path(data_dir, out_file), row.names = FALSE)
}

run_pvca("bcr_vgene_counts_scaled.csv", "pvca_bcr.csv")
run_pvca("tcr_vgene_counts_scaled.csv", "pvca_tcr.csv")
