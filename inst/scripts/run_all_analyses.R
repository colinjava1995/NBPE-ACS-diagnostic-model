#!/usr/bin/env Rscript
# =============================================================================
# run_all_analyses.R
# Master driver orchestrating the complete NBPE-ACS modeling and validation pipeline.
# Cohort-specific input tables (de-identified clinical, GEO GSE286509 RNA counts,
# GEO GSE286016 850K BMIQ beta matrix, and dual-cohort qPCR tables) are loaded by the
# caller from an institutional directory passed as args[1].
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  message("Usage: Rscript run_all_analyses.R <path_to_formatted_inputs_dir>")
  message("Loaded package helper functions via NBPEACS::score_locked_nbpe_acs and inst/scripts/01..04.")
  quit(save = "no", status = 0L)
}

data_dir <- args[1L]
source("R/nbpe_acs_pipeline.R")
source("inst/scripts/01_single_omic_rna_nested_cv.R")
source("inst/scripts/02_single_omic_methylation_nested_cv.R")
source("inst/scripts/03_multimodal_integration_and_permutations.R")
source("inst/scripts/04_qpcr_locking_external_validation_and_stats.R")

# Expected objects inside <data_dir>:
#   discovery77.rds  : list(counts_mat, clin77_df, y77, sample_ids77, protein_coding_genes, qpcr77_df)
#   methylation54.rds: list(beta_bmiq, meta54, y54, sample_ids54, idx54_in_77)
#   external224.rds  : list(ext224_df, y224, subtype, inflamm_cols)
disc <- readRDS(file.path(data_dir, "discovery77.rds"))
meth <- readRDS(file.path(data_dir, "methylation54.rds"))
ext  <- readRDS(file.path(data_dir, "external224.rds"))

# Primary single-omic & multimodal models do NOT restrict to protein-coding genes;
# protein_coding_genes is used ONLY for downstream qPCR target nomination (Step 8).
res_rna  <- run_single_omic_rna_nested_cv(disc$counts_mat, disc$y77, disc$sample_ids77,
                                          protein_coding_genes = disc$protein_coding_genes)
res_meth <- run_single_omic_methylation_nested_cv(meth$beta_bmiq, meth$meta54, meth$y54, meth$sample_ids54)
res_mm   <- run_multimodal_nested_cv(
  disc$counts_mat, disc$clin77_df, disc$y77, disc$sample_ids77,
  beta54 = meth$beta_bmiq, meta54 = meth$meta54, idx54_in_77 = meth$idx54_in_77,
  protein_coding_genes = disc$protein_coding_genes
)
res_fs   <- run_fixed_slot_sensitivity(
  disc$counts_mat, disc$clin77_df, disc$y77, disc$sample_ids77,
  beta54 = meth$beta_bmiq, meta54 = meth$meta54, idx54_in_77 = meth$idx54_in_77
)
locked   <- lock_discovery_qpcr_model(disc$qpcr77_df, disc$y77, disc$sample_ids77)
res_ext  <- evaluate_external_validation(
  ext$ext224_df, ext$y224,
  locked_obj = locked,
  yamamoto_fit = locked$yamamoto_refit,
  nebl_free_fit = locked$nebl_free,
  subtype_vec = ext$subtype,
  inflamm_cols = ext$inflamm_cols
)

print(res_rna$observed$metrics)
print(res_meth$observed$metrics)
print(res_mm$obs_77$metrics)
print(res_mm$obs_77$selection_freq)
print(res_mm$obs_54$metrics)
print(head(res_mm$qpcr_nomination, 5L))
print(res_fs$fixed_2rna_1clin_77$metrics)
print(locked$oof_metrics)
print(locked$selection_freq)
print(locked$coefficient_raw)
print(res_ext$metrics)
print(res_ext$comparators)
print(res_ext$incremental_inflam)
