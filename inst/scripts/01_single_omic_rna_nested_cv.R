#!/usr/bin/env Rscript
# =============================================================================
# 01_single_omic_rna_nested_cv.R
# Single-omic whole-blood RNA-seq repeated stratified 5x5 nested CV
# (edgeR TMM + robust quasi-likelihood screening strictly inside outer training
#  folds, |log2FC| ordering, |r| <= 0.50 pruning, 5-fold inner CV LASSO-Firth,
#  200 full-pipeline permutations, and downstream protein-coding qPCR nomination)
# =============================================================================

run_single_omic_rna_nested_cv <- function(
  counts_mat,
  y,
  sample_ids,
  protein_coding_genes = NULL,
  seeds = OUTER_SEEDS,
  fdr_cutoff = 0.05,
  lfc_cutoff = 1.5,
  corr_cutoff = 0.50,
  max_predictors = 3L,
  n_perm = 200L
) {
  suppressPackageStartupMessages({
    library(edgeR)
    library(data.table)
  })

  screen_and_tmm <- function(tr_idx, te_idx, yy_vec) {
    grp <- factor(yy_vec[tr_idx], levels = c(0L, 1L))
    d <- edgeR::DGEList(counts = counts_mat[, tr_idx, drop = FALSE], group = grp)
    keep <- edgeR::filterByExpr(d, group = grp)
    d <- d[keep, , keep.lib.sizes = FALSE]
    d <- edgeR::normLibSizes(d, method = "TMM")
    des <- model.matrix(~ grp)
    d <- edgeR::estimateDisp(d, des, robust = TRUE)
    fit <- edgeR::glmQLFit(d, des, robust = TRUE)
    qlf <- edgeR::glmQLFTest(fit, coef = 2L)
    tab <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
    tab$feature <- rownames(tab)
    tab$FDR <- p.adjust(tab$PValue, method = "BH")
    elig <- tab$feature[tab$FDR <= fdr_cutoff & abs(tab$logFC) >= lfc_cutoff]
    if (!length(elig)) {
      return(list(
        x_tr = matrix(numeric(), length(tr_idx), 0L),
        x_te = matrix(numeric(), length(te_idx), 0L),
        screened = character(),
        pruned = character(),
        tab = tab
      ))
    }

    # Reference-anchored pairwise TMM log2-CPM applied to held-out samples without outcome leakage
    kept_features <- rownames(d)
    tr_c <- counts_mat[kept_features, tr_idx, drop = FALSE]
    te_c <- counts_mat[kept_features, te_idx, drop = FALSE]
    d_norm <- edgeR::normLibSizes(edgeR::DGEList(counts = tr_c), method = "TMM")
    tr_eff <- d_norm$samples$lib.size * d_norm$samples$norm.factors
    uq <- apply(tr_c, 2L, function(z) quantile(z[z > 0], 0.75, na.rm = TRUE))
    ref_i <- which.min(abs(uq - mean(uq, na.rm = TRUE)))
    ref_nf <- d_norm$samples$norm.factors[ref_i]
    te_nf <- vapply(seq_len(ncol(te_c)), function(j) {
      pair <- cbind(tr_c[, ref_i], te_c[, j])
      nf <- edgeR::normLibSizes(pair, method = "TMM", refColumn = 1L)
      ref_nf * (nf[2L] / nf[1L])
    }, numeric(1L))
    te_eff <- colSums(te_c) * te_nf

    lcpm_tr <- log2(sweep(tr_c, 2L, tr_eff, "/") * 1e6 + 0.5)
    lcpm_te <- log2(sweep(te_c, 2L, te_eff, "/") * 1e6 + 0.5)
    ordered <- tab$feature[order(-abs(tab$logFC), tab$feature)]
    ordered_elig <- ordered[ordered %in% elig]
    # Primary RNA modeling retains all passing transcripts (no protein-coding filter)
    pruned <- greedy_corr_prune(t(lcpm_tr), ordered_elig, corr_cutoff)
    list(
      x_tr = t(lcpm_tr[pruned, , drop = FALSE]),
      x_te = t(lcpm_te[pruned, , drop = FALSE]),
      screened = elig,
      pruned = pruned,
      tab = tab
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
        outer_dat <- screen_and_tmm(tr, te, yy_vec)
        if (!length(outer_dat$screened)) {
          chosen_fit <- fit_lasso_firth_grid(outer_dat$x_tr, outer_dat$x_te, yy_vec[tr], max_predictors = max_predictors)[[1L]]
        } else {
          inner_f <- stratified_folds(yy_vec[tr], k = 5L, seed = s + 100L * f)
          in_mats <- list(); y_in_tr <- list(); y_in_val <- list()
          for (h in seq_len(5L)) {
            itr <- tr[inner_f != h]; ival <- tr[inner_f == h]
            idat <- screen_and_tmm(itr, ival, yy_vec)
            in_mats[[h]] <- list(x_train = idat$x_tr, x_val = idat$x_te)
            y_in_tr[[h]] <- yy_vec[itr]
            y_in_val[[h]] <- yy_vec[ival]
          }
          tuned <- tune_inner_cv(in_mats, y_in_tr, y_in_val, loss = "logloss")
          fit_grid <- fit_lasso_firth_grid(outer_dat$x_tr, outer_dat$x_te, yy_vec[tr], max_predictors = max_predictors)
          chosen_fit <- fit_grid[[tuned$chosen]]
        }
        oof_list[[length(oof_list) + 1L]] <- data.table::data.table(
          model = "RNA_primary", seed = s, fold = f, sample = sample_ids[te], y = yy_vec[te], p = chosen_fit$p
        )
        sel_records[[length(sel_records) + 1L]] <- list(
          seed = s, fold = f, screened = outer_dat$screened, pruned = outer_dat$pruned,
          selected = chosen_fit$selected, tab = outer_dat$tab[, c("feature", "logFC", "FDR")]
        )
      }
    }
    pred <- data.table::rbindlist(oof_list)
    P_mat <- wide_P(pred, model_name = "RNA_primary", patients = sample_ids)
    all_sel <- unlist(lapply(sel_records, `[[`, "selected"))
    list(
      pred = pred, P = P_mat,
      metrics = repeat_average(yy_vec, P_mat, list(c50 = 0.50)),
      selections = sel_records,
      selection_freq = sort(table(all_sel), decreasing = TRUE)
    )
  }

  observed <- run_one_pass(y, seeds)
  qpcr_nomination <- if (!is.null(protein_coding_genes)) {
    nominate_qpcr_targets(observed$selections, protein_coding_genes, top_n = 2L)
  } else NULL

  perm_aucs <- numeric(n_perm)
  if (n_perm > 0L) {
    for (b in seq_len(n_perm)) {
      set.seed(10000L + b)
      yb <- sample(y)
      perm_aucs[b] <- run_one_pass(yb, seeds)$metrics[["auc"]]
    }
  }
  list(observed = observed, qpcr_nomination = qpcr_nomination, perm_aucs = perm_aucs)
}

# Downstream assay-target nomination (applied ONLY after nested CV; never inside CV modeling)
nominate_qpcr_targets <- function(sel_records, protein_coding_genes, top_n = 2L) {
  screen_tab <- table(unlist(lapply(sel_records, `[[`, "screened")))
  prune_tab  <- table(unlist(lapply(sel_records, `[[`, "pruned")))
  all_f <- intersect(union(names(screen_tab), names(prune_tab)), protein_coding_genes)
  if (!length(all_f)) return(data.table::data.table())
  rank_mat <- vapply(sel_records, function(rec) {
    tb <- rec$tab
    rk <- rank(-abs(tb$logFC), ties.method = "average")
    names(rk) <- tb$feature
    out <- rep(NA_real_, length(all_f))
    m <- match(all_f, names(rk))
    out[!is.na(m)] <- rk[m[!is.na(m)]]
    out
  }, numeric(length(all_f)))
  dt <- data.table::data.table(
    feature = all_f,
    screen_count = as.integer(screen_tab[all_f]),
    prune_count = as.integer(prune_tab[all_f]),
    mean_lfc_rank = apply(rank_mat, 1L, mean, na.rm = TRUE)
  )
  dt[is.na(screen_count), screen_count := 0L]
  dt[is.na(prune_count), prune_count := 0L]
  data.table::setorder(dt, -prune_count, -screen_count, mean_lfc_rank, feature)
  dt[, nominated := seq_len(.N) <= top_n]
  dt
}
