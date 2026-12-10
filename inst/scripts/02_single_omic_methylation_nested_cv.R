#!/usr/bin/env Rscript
# =============================================================================
# 02_single_omic_methylation_nested_cv.R
# Single-omic Illumina 850K methylation repeated stratified 5x5 nested CV
# (outcome-blind BMIQ/EpiDISH upstream; within-fold age- & leukocyte-adjusted
#  limma top-50 ranking (~ group + age + Neu + CD8T + Bcell), |r| <= 0.70
#  pruning, 3-fold Brier inner CV LASSO-Firth, 200 full-pipeline permutations)
# =============================================================================

run_single_omic_methylation_nested_cv <- function(
  beta_bmiq,
  meta_df,
  y,
  sample_ids,
  seeds = c(42L, 123L, 999L, 2024L, 31415L),
  top_n = 50L,
  corr_cutoff = 0.70,
  max_predictors = 3L,
  n_perm = 200L
) {
  suppressPackageStartupMessages({
    library(limma)
    library(data.table)
  })

  # ComBat is strictly excluded from predictive modeling; covariate adjustment stays inside training folds
  rank_and_prune_cpgs <- function(tr_idx, te_idx, yy_vec) {
    df_tr <- meta_df[tr_idx, , drop = FALSE]
    df_tr$grp <- factor(yy_vec[tr_idx], levels = c(0L, 1L))
    des <- model.matrix(~ grp + age + Neu + CD8T + Bcell, data = df_tr)
    fit <- limma::eBayes(limma::lmFit(beta_bmiq[, tr_idx, drop = FALSE], des))
    tt <- limma::topTable(fit, coef = "grp1", number = top_n, sort.by = "P")
    cand <- rownames(tt)
    kept <- greedy_corr_prune(t(beta_bmiq[cand, tr_idx, drop = FALSE]), cand, corr_cutoff)
    list(
      x_tr = t(beta_bmiq[kept, tr_idx, drop = FALSE]),
      x_te = t(beta_bmiq[kept, te_idx, drop = FALSE]),
      selected_pool = kept
    )
  }

  run_one_pass <- function(yy_vec, pass_seeds) {
    oof_list <- list()
    sel_records <- list()
    for (s in pass_seeds) {
      outer_f <- stratified_folds(yy_vec, k = 5L, seed = s)
      for (f in seq_len(5L)) {
        tr <- which(outer_f != f)
        te <- which(outer_f == f)
        outer_dat <- rank_and_prune_cpgs(tr, te, yy_vec)
        inner_f <- stratified_folds(yy_vec[tr], k = 3L, seed = s + 100L * f)
        in_mats <- list(); y_in_tr <- list(); y_in_val <- list()
        for (h in seq_len(3L)) {
          itr <- tr[inner_f != h]; ival <- tr[inner_f == h]
          idat <- rank_and_prune_cpgs(itr, ival, yy_vec)
          in_mats[[h]] <- list(x_train = idat$x_tr, x_val = idat$x_te)
          y_in_tr[[h]] <- yy_vec[itr]
          y_in_val[[h]] <- yy_vec[ival]
        }
        tuned <- tune_inner_cv(in_mats, y_in_tr, y_in_val, loss = "brier")
        fit_grid <- fit_lasso_firth_grid(outer_dat$x_tr, outer_dat$x_te, yy_vec[tr], max_predictors = max_predictors)
        chosen_fit <- fit_grid[[tuned$chosen]]
        oof_list[[length(oof_list) + 1L]] <- data.table::data.table(
          seed = s, fold = f, sample = sample_ids[te], y = yy_vec[te], p = chosen_fit$p
        )
        sel_records[[length(sel_records) + 1L]] <- chosen_fit$selected
      }
    }
    pred <- data.table::rbindlist(oof_list)
    P_mat <- data.table::dcast(pred, sample ~ seed, value.var = "p")
    P_mat <- as.matrix(P_mat[match(sample_ids, P_mat$sample), -1L])
    list(pred = pred, P = P_mat, metrics = repeat_average(yy_vec, P_mat, list(c50 = 0.50)), selections = sel_records)
  }

  observed <- run_one_pass(y, seeds)
  perm_aucs <- numeric(n_perm)
  if (n_perm > 0L) {
    for (b in seq_len(n_perm)) {
      set.seed(20000L + b)
      yb <- sample(y)
      perm_aucs[b] <- run_one_pass(yb, seeds)$metrics[["auc"]]
    }
  }
  list(observed = observed, perm_aucs = perm_aucs)
}
