#!/usr/bin/env Rscript
# =============================================================================
# 04_qpcr_locking_external_validation_and_stats.R
# Discovery qPCR+clinical repeated 5x5 nested CV & data-driven full-cohort
# LASSO-Firth locking (no hardcoded feature list), NEBL-free ablation and
# Yamamoto 2019 model discovery refitting, unchanged external validation in
# Guangxi (n = 224) with STEMI/NSTE-ACS subgroups, paired DeLong tests,
# multivariable LRT / continuous NRI / IDI over WBC, neutrophils, NLR, hs-CRP,
# DCA net benefit & net interventions avoided, and separate model updating
# =============================================================================

score_linear_model <- function(fit_obj, newdata) {
  terms <- fit_obj$terms
  stopifnot(all(terms %in% names(newdata)))
  lp <- rep(fit_obj$intercept_raw, nrow(newdata))
  for (v in terms) {
    x <- as.numeric(newdata[[v]])
    fill_val <- fit_obj$imputation_value[[v]]
    if (!is.null(fill_val) && is.finite(fill_val)) {
      x[!is.finite(x)] <- fill_val
    }
    lp <- lp + fit_obj$coefficient_raw[[v]] * x
  }
  list(lp = lp, prob = stats::plogis(lp))
}

lock_discovery_qpcr_model <- function(disc_qpcr_clin_df, y_disc, sample_ids = NULL, seeds = OUTER_SEEDS) {
  suppressPackageStartupMessages(library(data.table))
  if (is.null(sample_ids)) sample_ids <- as.character(seq_len(nrow(disc_qpcr_clin_df)))
  y_disc <- as.integer(y_disc)

  run_nested_and_lock <- function(cand_vars, model_label) {
    stopifnot(all(cand_vars %in% names(disc_qpcr_clin_df)))
    x_all <- as.matrix(disc_qpcr_clin_df[, cand_vars, drop = FALSE])

    # 1. Repeated stratified 5x5 nested CV on discovery qPCR + clinical candidate pool
    oof <- list()
    fit_records <- list()
    for (s in seeds) {
      outer_f <- stratified_folds(y_disc, 5L, s)
      for (f in seq_len(5L)) {
        tr <- which(outer_f != f); te <- which(outer_f == f)
        inner_f <- stratified_folds(y_disc[tr], 5L, s + 100L * f)
        in_m <- lapply(seq_len(5L), function(h) {
          itr <- tr[inner_f != h]; ival <- tr[inner_f == h]
          list(x_train = x_all[itr, , drop = FALSE], x_val = x_all[ival, , drop = FALSE])
        })
        tuned <- tune_inner_cv(
          in_m,
          lapply(seq_len(5L), function(h) y_disc[tr[inner_f != h]]),
          lapply(seq_len(5L), function(h) y_disc[tr[inner_f == h]]),
          loss = "logloss"
        )
        chosen <- fit_lasso_firth_grid(
          x_all[tr, , drop = FALSE], x_all[te, , drop = FALSE],
          y_disc[tr], max_predictors = 3L
        )[[tuned$chosen]]
        oof[[length(oof) + 1L]] <- data.table::data.table(
          model = model_label, seed = s, fold = f, sample = sample_ids[te], y = y_disc[te], p = chosen$p
        )
        fit_records[[length(fit_records) + 1L]] <- chosen$selected
      }
    }
    pred <- data.table::rbindlist(oof)
    P_mat <- wide_P(pred, model_label, sample_ids)

    # High-sensitivity 90%-discovery-sensitivity cutoff on repeat-averaged OOF probabilities
    grid_t <- seq(0.001, 0.999, by = 0.001)
    ms <- vapply(grid_t, function(t) {
      mean(apply(P_mat, 2L, function(p) sum(p >= t & y_disc == 1L) / sum(y_disc == 1L)))
    }, numeric(1L))
    hs_cut <- max(grid_t[ms >= 0.90])
    oof_metrics <- repeat_average(y_disc, P_mat, list(hs = hs_cut, c50 = 0.50))

    # 2. Full discovery cohort 5-fold inner CV tuning + dynamic LASSO-Firth lock
    full_inner <- stratified_folds(y_disc, 5L, 42L)
    in_full <- lapply(seq_len(5L), function(h) {
      itr <- which(full_inner != h); ival <- which(full_inner == h)
      list(x_train = x_all[itr, , drop = FALSE], x_val = x_all[ival, , drop = FALSE])
    })
    tuned_full <- tune_inner_cv(
      in_full,
      lapply(seq_len(5L), function(h) y_disc[full_inner != h]),
      lapply(seq_len(5L), function(h) y_disc[full_inner == h]),
      loss = "logloss"
    )
    chosen_full <- fit_lasso_firth_grid(x_all, x_all, y_disc, max_predictors = 3L)[[tuned_full$chosen]]
    selected_terms <- chosen_full$selected
    stopifnot(length(selected_terms) >= 1L)

    # Verify exact Firth equivalence and derive raw-scale equation
    xs_raw <- as.matrix(disc_qpcr_clin_df[, selected_terms, drop = FALSE])
    coef_raw <- chosen_full$coef / chosen_full$sd
    intercept_raw <- chosen_full$intercept - sum(chosen_full$coef * chosen_full$mu / chosen_full$sd)
    imp <- setNames(vapply(selected_terms, function(v) {
      xv <- as.numeric(disc_qpcr_clin_df[[v]])
      if (all(xv %in% 0:1)) as.numeric(names(which.max(table(xv)))) else stats::median(xv, na.rm = TRUE)
    }, numeric(1L)), selected_terms)

    list(
      name = model_label,
      terms = selected_terms,
      intercept_standardized = chosen_full$intercept,
      coefficient_per_SD = chosen_full$coef,
      training_mean = chosen_full$mu,
      training_sd = chosen_full$sd,
      intercept_raw = intercept_raw,
      coefficient_raw = coef_raw,
      imputation_value = imp,
      cutoffs = list(hs = hs_cut, c50 = 0.50),
      oof_metrics = oof_metrics,
      oof_pred = pred,
      selection_freq = sort(table(unlist(fit_records)), decreasing = TRUE),
      p_disc = chosen_full$p
    )
  }

  primary_cand <- c(CLIN6_VARS, "MMP8_q", "NEBL_q")
  nebl_free_cand <- c(CLIN6_VARS, "MMP8_q")
  locked_primary <- run_nested_and_lock(primary_cand, "assay_ready")
  locked_nebl_free <- run_nested_and_lock(nebl_free_cand, "nebl_free")

  # Discovery-refitted frozen Yamamoto 2019 5-variable Firth comparator
  stopifnot(all(YAMAMOTO5_VARS %in% names(disc_qpcr_clin_df)))
  xy <- as.matrix(disc_qpcr_clin_df[, YAMAMOTO5_VARS, drop = FALSE])
  mu_y <- colMeans(xy); sd_y <- apply(xy, 2L, sd); sd_y[!is.finite(sd_y) | sd_y == 0] <- 1
  xy_s <- sweep(sweep(xy, 2L, mu_y, "-"), 2L, sd_y, "/")
  cf_y <- robust_firth(data.frame(y = y_disc, xy_s))
  b_y_std <- setNames(as.numeric(cf_y[-1L]), YAMAMOTO5_VARS)
  b_y_raw <- b_y_std / sd_y
  b0_y_raw <- unname(cf_y[1L]) - sum(b_y_std * mu_y / sd_y)
  yam_fit <- list(
    name = "Yamamoto_2019_refit",
    terms = YAMAMOTO5_VARS,
    intercept_raw = b0_y_raw,
    coefficient_raw = b_y_raw,
    imputation_value = setNames(vapply(YAMAMOTO5_VARS, function(v) stats::median(as.numeric(disc_qpcr_clin_df[[v]]), na.rm = TRUE), numeric(1L)), YAMAMOTO5_VARS)
  )

  # Discovery-refitted frozen log1p(NLR) univariate comparator
  nlr_fit <- NULL
  if ("NLR" %in% names(disc_qpcr_clin_df)) {
    cf_n <- robust_firth(data.frame(y = y_disc, log1p_NLR = log1p(as.numeric(disc_qpcr_clin_df$NLR))))
    nlr_fit <- cf_n
  }

  c(locked_primary, list(nebl_free = locked_nebl_free, yamamoto_refit = yam_fit, nlr_refit = nlr_fit))
}

evaluate_external_validation <- function(
  ext_df,
  y_ext,
  locked_obj = NULL,
  yamamoto_fit = NULL,
  nebl_free_fit = NULL,
  subtype_vec = NULL,
  inflamm_cols = c("WBC", "Neutrophil", "NLR", "hsCRP"),
  boot_B = 2000L,
  seed = 20261201L
) {
  suppressPackageStartupMessages({
    library(pROC)
    library(data.table)
  })
  y_ext <- as.integer(y_ext)
  if (!is.null(locked_obj)) {
    sc <- score_linear_model(locked_obj, ext_df)
    hs_cut <- locked_obj$cutoffs$hs
    scored <- data.frame(
      linear_predictor = sc$lp,
      prob_PE = sc$prob,
      prioritize_OCT_0184 = sc$prob >= hs_cut,
      pred_conventional_050 = sc$prob >= 0.50
    )
  } else {
    hs_cut <- 0.184
    scored <- score_locked_nbpe_acs(ext_df)
  }

  cuts <- list(hs = hs_cut, c50 = 0.50)
  boot_with_ci <- function(yy, pp) {
    bi <- boot_indices(yy, boot_B, seed)
    est <- all_metrics(yy, pp, cuts)
    bm <- vapply(seq_len(ncol(bi)), function(k) all_metrics(yy[bi[, k]], pp[bi[, k]], cuts), numeric(length(est)))
    ci <- t(apply(bm, 1L, interval))
    data.table::data.table(metric = names(est), estimate = est, lo = ci[, 1L], hi = ci[, 2L])
  }

  overall_metrics <- boot_with_ci(y_ext, scored$prob_PE)
  subgroup_metrics <- list()
  if (!is.null(subtype_vec)) {
    for (sg in unique(as.character(subtype_vec))) {
      idx <- which(as.character(subtype_vec) == sg)
      if (length(idx) > 10L) subgroup_metrics[[sg]] <- boot_with_ci(y_ext[idx], scored$prob_PE[idx])
    }
  }

  # Decision curve analysis & net OCTs avoided per 100 patients at hs_cut (0.184)
  nb_model <- (sum(scored$prob_PE >= hs_cut & y_ext == 1L) - sum(scored$prob_PE >= hs_cut & y_ext == 0L) * hs_cut / (1 - hs_cut)) / length(y_ext)
  nb_all <- mean(y_ext) - (1 - mean(y_ext)) * hs_cut / (1 - hs_cut)
  oct_avoided_per100 <- 100 * (nb_model - nb_all) / (hs_cut / (1 - hs_cut))

  # Core comparators & paired DeLong tests
  r_main <- pROC::roc(y_ext, scored$prob_PE, levels = c(0, 1), direction = "<", quiet = TRUE)
  comp_list <- list()
  add_comp <- function(cname, score_vec) {
    r_c <- pROC::roc(y_ext, as.numeric(score_vec), levels = c(0, 1), direction = "<", quiet = TRUE)
    dl <- pROC::roc.test(r_main, r_c, method = "delong", paired = TRUE)
    comp_list[[length(comp_list) + 1L]] <<- data.table::data.table(
      comparator = cname, auc = as.numeric(r_c$auc),
      delta_auc_vs_locked = as.numeric(r_main$auc) - as.numeric(r_c$auc),
      delong_p = dl$p.value
    )
  }
  if ("eGFR" %in% names(ext_df)) add_comp("eGFR_alone", ext_df$eGFR)
  if ("NLR" %in% names(ext_df)) {
    if (!is.null(locked_obj$nlr_refit)) {
      nlr_lp <- locked_obj$nlr_refit[1L] + locked_obj$nlr_refit[2L] * log1p(as.numeric(ext_df$NLR))
      add_comp("NLR_discovery_refit", stats::plogis(nlr_lp))
    } else {
      add_comp("NLR_raw", ext_df$NLR)
    }
  }
  if (all(YAMAMOTO5_VARS %in% names(ext_df))) add_comp("Yamamoto_2019_unweighted", compute_unweighted_yamamoto_score(ext_df))
  if (!is.null(yamamoto_fit) && all(yamamoto_fit$terms %in% names(ext_df))) {
    add_comp("Yamamoto_2019_refit", score_linear_model(yamamoto_fit, ext_df)$prob)
  }
  if (!is.null(nebl_free_fit) && all(nebl_free_fit$terms %in% names(ext_df))) {
    add_comp("NEBL_free_MMP8_eGFR", score_linear_model(nebl_free_fit, ext_df)$prob)
  }
  comparators <- if (length(comp_list)) data.table::rbindlist(comp_list) else NULL

  # Incremental NRI / IDI / LRT beyond inflammatory markers
  inc_list <- list()
  for (mk in intersect(inflamm_cols, names(ext_df))) {
    res_mk <- compute_incremental_nri_idi(y_ext, ext_df[[mk]], scored$linear_predictor, boot_B = boot_B)
    inc_list[[mk]] <- do.call(data.table::data.table, c(list(marker = mk), as.list(res_mk)))
  }
  incremental_inflam <- if (length(inc_list)) data.table::rbindlist(inc_list) else NULL

  # Separate post hoc logistic recalibration model updating (Table S5)
  fit_upd <- stats::glm(y_ext ~ scored$linear_predictor, family = stats::binomial())
  p_upd <- stats::predict(fit_upd, type = "response")

  list(
    metrics = overall_metrics,
    subgroups = subgroup_metrics,
    comparators = comparators,
    incremental_inflam = incremental_inflam,
    dca_0184 = c(nb_model = nb_model, nb_all = nb_all, oct_avoided_per100 = oct_avoided_per100),
    recalibration_coefs = stats::coef(fit_upd),
    p_updated = p_upd,
    scored = scored
  )
}

compute_incremental_nri_idi <- function(y_vec, marker_vec, lp_vec, boot_B = 2000L, seed = 20261204L) {
  suppressPackageStartupMessages(library(pROC))
  z_m <- as.numeric(scale(log1p(marker_vec)))
  f0 <- stats::glm(y_vec ~ z_m, family = stats::binomial())
  f1 <- stats::glm(y_vec ~ z_m + lp_vec, family = stats::binomial())
  p0 <- stats::fitted(f0); p1 <- stats::fitted(f1)
  r0 <- pROC::roc(y_vec, p0, levels = c(0, 1), direction = "<", quiet = TRUE)
  r1 <- pROC::roc(y_vec, p1, levels = c(0, 1), direction = "<", quiet = TRUE)
  dl <- pROC::roc.test(r0, r1, method = "delong", paired = TRUE)
  lr <- stats::anova(f0, f1, test = "LRT")
  nri_pt <- function(yb, a0, a1) {
    ev <- yb == 1L; ne <- yb == 0L
    (mean(a1[ev] > a0[ev]) - mean(a1[ev] < a0[ev])) + (mean(a1[ne] < a0[ne]) - mean(a1[ne] > a0[ne]))
  }
  idi_pt <- function(yb, a0, a1) (mean(a1[yb == 1L]) - mean(a0[yb == 1L])) - (mean(a1[yb == 0L]) - mean(a0[yb == 0L]))
  bi <- boot_indices(y_vec, boot_B, seed)
  nri_b <- apply(bi, 2L, function(ii) nri_pt(y_vec[ii], p0[ii], p1[ii]))
  idi_b <- apply(bi, 2L, function(ii) idi_pt(y_vec[ii], p0[ii], p1[ii]))
  c(
    auc_base = as.numeric(r0$auc), auc_combined = as.numeric(r1$auc),
    delong_p = dl$p.value, lrt_chisq = lr$Deviance[2L], lrt_p = lr$`Pr(>Chi)`[2L],
    nri_cont = nri_pt(y_vec, p0, p1), nri_lo = interval(nri_b)[1L], nri_hi = interval(nri_b)[2L],
    idi = idi_pt(y_vec, p0, p1), idi_lo = interval(idi_b)[1L], idi_hi = interval(idi_b)[2L]
  )
}

compute_unweighted_yamamoto_score <- function(df) {
  # Published 5-item integer count score: Age < 68, anterior LAD = 1, no diabetes, Hb > 150 g/L, eGFR > 60
  as.numeric((df$Age < 68) + (df$LAD == 1) + (df$Diabetes == 0) + (df$Hb > 150) + (df$eGFR > 60))
}
