#!/usr/bin/env Rscript
# =============================================================================
# 03_multimodal_integration_and_permutations.R
# Multimodal repeated stratified 5x5 nested CV in discovery (n = 77 RNA+clin)
# and paired methylation subset (n = 54 RNA+CpG+clin), step-7 CpG decision gate,
# downstream protein-coding qPCR target nomination, fixed-slot sensitivity checks,
# and B = 200 label permutations (upper-quartile + limma-trend inside permutations)
# =============================================================================

run_multimodal_nested_cv <- function(
  counts77,
  clin77_df,
  y77,
  sample_ids77,
  beta54 = NULL,
  meta54 = NULL,
  idx54_in_77 = NULL,
  protein_coding_genes = NULL,
  seeds = OUTER_SEEDS,
  n_perm = 200L
) {
  suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(data.table)
  })

  # Methylation-subset fold generator matching the paired 54-patient nested CV design
  meth_folds <- function(yy, k, seed) {
    set.seed(seed)
    f <- integer(length(yy))
    for (cl in unique(yy)) {
      ii <- which(yy == cl)
      f[ii] <- sample(rep(seq_len(k), length.out = length(ii)))
    }
    f
  }

  clin_block <- function(clin_mat, tr, te) {
    X <- clin_mat[tr, , drop = FALSE]
    Xt <- clin_mat[te, , drop = FALSE]
    for (v in colnames(X)) {
      bin <- all(na.omit(X[, v]) %in% 0:1)
      fill <- if (bin) as.numeric(names(which.max(table(X[, v])))) else median(X[, v], na.rm = TRUE)
      X[is.na(X[, v]), v] <- fill
      Xt[is.na(Xt[, v]), v] <- fill
    }
    mu <- colMeans(X)
    s <- apply(X, 2L, sd)
    s[!is.finite(s) | s == 0] <- 1
    list(
      x_tr = sweep(sweep(X, 2L, mu, "-"), 2L, s, "/"),
      x_te = sweep(sweep(Xt, 2L, mu, "-"), 2L, s, "/")
    )
  }

  prep_multimodal_fold <- function(counts_sub, clin_mat, tr, te, y_cur,
                                   beta_sub = NULL, meta_sub = NULL, use_limma_perm = FALSE) {
    grp <- factor(y_cur[tr], levels = c(0L, 1L))
    rna_screened <- character()
    rna_kept <- character()
    rna_tab <- NULL
    if (!use_limma_perm) {
      d <- edgeR::DGEList(counts = counts_sub[, tr, drop = FALSE], group = grp)
      keep <- edgeR::filterByExpr(d, group = grp)
      d <- d[keep, , keep.lib.sizes = FALSE]
      d <- edgeR::normLibSizes(d, method = "TMM")
      des <- model.matrix(~ grp)
      d <- edgeR::estimateDisp(d, des, robust = TRUE)
      fit <- edgeR::glmQLFit(d, des, robust = TRUE)
      tab <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2L), n = Inf, sort.by = "none")$table
      tab$feature <- rownames(tab)
      tab$FDR <- p.adjust(tab$PValue, method = "BH")
      rna_tab <- tab[, c("feature", "logFC", "FDR")]
      # Primary multimodal modeling retains all passing transcripts (no protein-coding filter)
      elig <- tab$feature[tab$FDR <= 0.05 & abs(tab$logFC) >= 1.5]
      rna_screened <- elig
      if (length(elig)) {
        kept_f <- rownames(d)
        tr_c <- counts_sub[kept_f, tr, drop = FALSE]
        te_c <- counts_sub[kept_f, te, drop = FALSE]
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
        rna_kept <- greedy_corr_prune(t(lcpm_tr), ordered[ordered %in% elig], 0.50)
        x_tr_rna <- t(lcpm_tr[rna_kept, , drop = FALSE])
        x_te_rna <- t(lcpm_te[rna_kept, , drop = FALSE])
      } else {
        x_tr_rna <- matrix(numeric(), length(tr), 0L)
        x_te_rna <- matrix(numeric(), length(te), 0L)
      }
    } else {
      # Simplified screening used inside B = 200 permutation runs (STAR Methods)
      keep <- edgeR::filterByExpr(counts_sub[, tr, drop = FALSE], group = grp)
      d <- edgeR::calcNormFactors(edgeR::DGEList(counts_sub[keep, tr, drop = FALSE]), method = "upperquartile")
      v <- log2(sweep(counts_sub[keep, tr, drop = FALSE], 2L, d$samples$lib.size * d$samples$norm.factors, "/") * 1e6 + 0.5)
      fit <- limma::eBayes(limma::lmFit(v, model.matrix(~ grp)), trend = TRUE)
      tt <- limma::topTable(fit, coef = 2L, number = Inf, sort.by = "none")
      tt$feature <- rownames(tt)
      elig <- tt$feature[tt$adj.P.Val <= 0.05 & abs(tt$logFC) >= 1.5]
      rna_screened <- elig
      if (length(elig)) {
        ordered <- tt$feature[order(-abs(tt$logFC), tt$feature)]
        rna_kept <- greedy_corr_prune(t(v), ordered[ordered %in% elig], 0.50)
        x_tr_rna <- t(v[rna_kept, , drop = FALSE])
        te_raw <- counts_sub[rna_kept, te, drop = FALSE]
        x_te_rna <- t(log2(sweep(te_raw, 2L, colSums(counts_sub[keep, te, drop = FALSE]), "/") * 1e6 + 0.5))
      } else {
        x_tr_rna <- matrix(numeric(), length(tr), 0L)
        x_te_rna <- matrix(numeric(), length(te), 0L)
      }
    }

    cb <- clin_block(clin_mat, tr, te)
    x_tr <- cbind(x_tr_rna, cb$x_tr)
    x_te <- cbind(x_te_rna, cb$x_te)

    cpg_kept <- character()
    if (!is.null(beta_sub) && !is.null(meta_sub)) {
      # Exact moderated-t screening (~ age + Neu + CD8T + Bcell + groupPE) via QR projection + limma::squeezeVar
      df_m <- meta_sub[tr, , drop = FALSE]
      Z <- model.matrix(~ age + Neu + CD8T + Bcell, data = df_m)
      q <- qr(Z)
      Q <- qr.Q(q)
      y_tr <- as.numeric(y_cur[tr])
      v <- as.numeric(y_tr - Q %*% crossprod(Q, y_tr))
      den <- sum(v * v)
      df_res <- length(tr) - q$rank - 1L
      B_tr <- beta_sub[, tr, drop = FALSE]
      bq <- B_tr %*% Q
      ss <- pmax(rowSums(B_tr * B_tr) - rowSums(bq * bq), 0)
      num <- as.numeric(B_tr %*% v)
      eff <- num / den
      sv <- limma::squeezeVar(pmax(ss - num * num / den, 1e-15) / df_res, df = df_res)
      tstat <- eff * sqrt(den) / sqrt(sv$var.post)
      cut100 <- sort.int(-abs(tstat), partial = 100L)[100L]
      cand_idx <- which(-abs(tstat) <= cut100)
      cand_idx <- cand_idx[order(-abs(tstat[cand_idx]), rownames(beta_sub)[cand_idx])]
      cpgs <- rownames(beta_sub)[head(cand_idx, 50L)]
      sd_c <- apply(beta_sub[cpgs, tr, drop = FALSE], 1L, sd)
      cpgs <- cpgs[is.finite(sd_c) & sd_c > 1e-8]
      cpg_kept <- greedy_corr_prune(t(beta_sub[cpgs, tr, drop = FALSE]), cpgs, 0.70)
      if (length(cpg_kept)) {
        X_c <- t(beta_sub[cpg_kept, tr, drop = FALSE])
        Xt_c <- t(beta_sub[cpg_kept, te, drop = FALSE])
        mu_c <- colMeans(X_c); sd_ck <- apply(X_c, 2L, sd)
        X_c <- sweep(sweep(X_c, 2L, mu_c, "-"), 2L, sd_ck, "/")
        Xt_c <- sweep(sweep(Xt_c, 2L, mu_c, "-"), 2L, sd_ck, "/")
        x_tr <- cbind(x_tr, X_c)
        x_te <- cbind(x_te, Xt_c)
      }
    }
    list(x_tr = x_tr, x_te = x_te, rna_screened = rna_screened, rna_kept = rna_kept,
         cpg_kept = cpg_kept, rna_tab = rna_tab)
  }

  run_cohort <- function(counts_sub, clin_df, yy, ids, beta_sub = NULL, meta_sub = NULL,
                         use_limma_perm = FALSE, is_paired54 = FALSE) {
    clin_mat <- as.matrix(clin_df[, CLIN6_VARS, drop = FALSE])
    oof <- list()
    fit_records <- list()
    K_in <- if (is_paired54) 3L else 5L
    for (s in seeds) {
      outer_f <- if (is_paired54) meth_folds(yy, 5L, s) else stratified_folds(yy, 5L, s)
      for (f in seq_len(5L)) {
        tr <- which(outer_f != f); te <- which(outer_f == f)
        odat <- prep_multimodal_fold(counts_sub, clin_mat, tr, te, yy, beta_sub, meta_sub, use_limma_perm)
        inner_f <- if (is_paired54) meth_folds(yy[tr], K_in, s * 100L + f) else stratified_folds(yy[tr], K_in, s + 100L * f)
        in_m <- lapply(seq_len(K_in), function(h) {
          idat <- prep_multimodal_fold(counts_sub, clin_mat, tr[inner_f != h], tr[inner_f == h], yy, beta_sub, meta_sub, use_limma_perm)
          list(x_train = idat$x_tr, x_val = idat$x_te)
        })
        tuned <- tune_inner_cv(in_m, lapply(seq_len(K_in), function(h) yy[tr[inner_f != h]]),
                               lapply(seq_len(K_in), function(h) yy[tr[inner_f == h]]), loss = "logloss")
        chosen <- fit_lasso_firth_grid(odat$x_tr, odat$x_te, yy[tr], max_predictors = 3L)[[tuned$chosen]]
        oof[[length(oof) + 1L]] <- data.table::data.table(seed = s, fold = f, sample = ids[te], y = yy[te], p = chosen$p)
        fit_records[[length(fit_records) + 1L]] <- list(
          seed = s, fold = f, selected = chosen$selected, status = chosen$status,
          screened = odat$rna_screened, pruned = odat$rna_kept,
          cpg_kept = odat$cpg_kept, tab = odat$rna_tab
        )
      }
    }
    pred <- data.table::rbindlist(oof)
    pw <- data.table::dcast(pred, sample ~ seed, value.var = "p")
    P_mat <- as.matrix(pw[match(ids, pw$sample), -1L])
    all_sel <- unlist(lapply(fit_records, `[[`, "selected"))
    n_intercept_only <- sum(vapply(fit_records, function(r) length(r$selected) == 0L, logical(1L)))
    list(
      metrics = repeat_average(yy, P_mat, list(c50 = 0.50)),
      pred = pred,
      P = P_mat,
      fits = fit_records,
      selection_freq = sort(table(all_sel), decreasing = TRUE),
      n_intercept_only = n_intercept_only
    )
  }

  obs_77 <- run_cohort(counts77, clin77_df, y77, sample_ids77, use_limma_perm = FALSE, is_paired54 = FALSE)
  qpcr_nomination <- if (!is.null(protein_coding_genes) && exists("nominate_qpcr_targets")) {
    nominate_qpcr_targets(obs_77$fits, protein_coding_genes, top_n = 2L)
  } else NULL

  obs_54 <- NULL
  if (!is.null(beta54) && !is.null(idx54_in_77)) {
    obs_54 <- run_cohort(counts77[, idx54_in_77, drop = FALSE], clin77_df[idx54_in_77, ],
                         y77[idx54_in_77], sample_ids77[idx54_in_77], beta54, meta54,
                         use_limma_perm = FALSE, is_paired54 = TRUE)
  }

  perm_77 <- numeric(n_perm)
  perm_54 <- if (!is.null(obs_54)) numeric(n_perm) else NULL
  if (n_perm > 0L) {
    for (b in seq_len(n_perm)) {
      set.seed(30000L + b)
      yb77 <- sample(y77)
      perm_77[b] <- run_cohort(counts77, clin77_df, yb77, sample_ids77, use_limma_perm = TRUE, is_paired54 = FALSE)$metrics[["auc"]]
      if (!is.null(obs_54)) {
        set.seed(40000L + b)
        yb54 <- sample(y77[idx54_in_77])
        perm_54[b] <- run_cohort(counts77[, idx54_in_77, drop = FALSE], clin77_df[idx54_in_77, ],
                                 yb54, sample_ids77[idx54_in_77], beta54, meta54,
                                 use_limma_perm = TRUE, is_paired54 = TRUE)$metrics[["auc"]]
      }
    }
  }

  list(
    obs_77 = obs_77,
    obs_54 = obs_54,
    qpcr_nomination = qpcr_nomination,
    perm_aucs_77 = perm_77,
    perm_aucs_54 = perm_54
  )
}

run_fixed_slot_sensitivity <- function(
  counts77,
  clin77_df,
  y77,
  sample_ids77,
  beta54 = NULL,
  meta54 = NULL,
  idx54_in_77 = NULL,
  seeds = OUTER_SEEDS
) {
  # Sensitivity-only fixed-slot multimodal comparators (Table S8):
  #   - n = 77: top-2 non-redundant RNA + 1-of-6 clinical selected by 3-fold inner Brier
  #   - n = 54: top-1 RNA + top-1 adjusted CpG + 1-of-6 clinical vs. CpG-free top-1 RNA + 1-of-6
  suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(data.table)
  })

  top_k_rna <- function(counts_sub, tr, te, y_cur, k_rna) {
    grp <- factor(y_cur[tr], levels = c(0L, 1L))
    d <- edgeR::DGEList(counts = counts_sub[, tr, drop = FALSE], group = grp)
    keep <- edgeR::filterByExpr(d, group = grp)
    d <- edgeR::normLibSizes(d[keep, , keep.lib.sizes = FALSE], method = "TMM")
    des <- model.matrix(~ grp)
    fit <- edgeR::glmQLFit(edgeR::estimateDisp(d, des, robust = TRUE), des, robust = TRUE)
    tab <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2L), n = Inf, sort.by = "none")$table
    tab$feature <- rownames(tab)
    tab$FDR <- p.adjust(tab$PValue, method = "BH")
    elig <- tab$feature[tab$FDR <= 0.05 & abs(tab$logFC) >= 1.5]
    kept_f <- rownames(d)
    tr_c <- counts_sub[kept_f, tr, drop = FALSE]; te_c <- counts_sub[kept_f, te, drop = FALSE]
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
    kept <- head(greedy_corr_prune(t(lcpm_tr), ordered[ordered %in% elig], 0.50), k_rna)
    list(x_tr = t(lcpm_tr[kept, , drop = FALSE]), x_te = t(lcpm_te[kept, , drop = FALSE]), rna_names = kept)
  }

  eval_fixed <- function(counts_sub, clin_df, yy, ids, k_rna, beta_sub = NULL, meta_sub = NULL) {
    clin_mat <- as.data.frame(clin_df[, CLIN6_VARS, drop = FALSE])
    oof <- list()
    chosen_clin <- character()
    for (s in seeds) {
      outer_f <- stratified_folds(yy, 5L, s)
      for (f in seq_len(5L)) {
        tr <- which(outer_f != f); te <- which(outer_f == f)
        or_rna <- top_k_rna(counts_sub, tr, te, yy, k_rna)
        inner_f <- stratified_folds(yy[tr], 3L, s + 100L * f)
        in_tr_list <- list(); in_te_list <- list()
        for (h in seq_len(3L)) {
          itr <- tr[inner_f != h]; ival <- tr[inner_f == h]
          ir <- top_k_rna(counts_sub, itr, ival, yy, k_rna)
          x_tr_h <- ir$x_tr; x_te_h <- ir$x_te
          if (!is.null(beta_sub) && !is.null(meta_sub)) {
            df_m <- meta_sub[itr, , drop = FALSE]; df_m$groupPE <- as.integer(yy[itr])
            f_m <- limma::eBayes(limma::lmFit(beta_sub[, itr, drop = FALSE], model.matrix(~ age + Neu + CD8T + Bcell + groupPE, data = df_m)))
            top_cpg <- rownames(beta_sub)[order(-abs(f_m$t[, "groupPE"]), rownames(beta_sub))[1L]]
            x_tr_h <- cbind(x_tr_h, cpg1 = as.numeric(beta_sub[top_cpg, itr]))
            x_te_h <- cbind(x_te_h, cpg1 = as.numeric(beta_sub[top_cpg, ival]))
          }
          in_tr_list[[as.character(h)]] <- x_tr_h
          in_te_list[[as.character(h)]] <- x_te_h
        }
        best_c <- select_clinical_inner_brier(in_tr_list, in_te_list, clin_mat[tr, , drop = FALSE], clin_mat[tr, , drop = FALSE], yy[tr], inner_f)
        chosen_clin <- c(chosen_clin, best_c)
        x_tr_f <- cbind(or_rna$x_tr, clin = clin_mat[tr, best_c])
        x_te_f <- cbind(or_rna$x_te, clin = clin_mat[te, best_c])
        if (!is.null(beta_sub) && !is.null(meta_sub)) {
          df_mo <- meta_sub[tr, , drop = FALSE]; df_mo$groupPE <- as.integer(yy[tr])
          f_mo <- limma::eBayes(limma::lmFit(beta_sub[, tr, drop = FALSE], model.matrix(~ age + Neu + CD8T + Bcell + groupPE, data = df_mo)))
          top_cpg_o <- rownames(beta_sub)[order(-abs(f_mo$t[, "groupPE"]), rownames(beta_sub))[1L]]
          x_tr_f <- cbind(x_tr_f, cpg1 = as.numeric(beta_sub[top_cpg_o, tr]))
          x_te_f <- cbind(x_te_f, cpg1 = as.numeric(beta_sub[top_cpg_o, te]))
        }
        mu <- colMeans(x_tr_f); sd_f <- apply(x_tr_f, 2L, sd); sd_f[!is.finite(sd_f) | sd_f < 1e-8] <- 1
        cf <- robust_firth(data.frame(y = yy[tr], scale(x_tr_f, center = mu, scale = sd_f)))
        p_te <- safe_prob(plogis(cf[1L] + drop(scale(x_te_f, center = mu, scale = sd_f) %*% cf[-1L])))
        oof[[length(oof) + 1L]] <- data.table::data.table(seed = s, fold = f, sample = ids[te], y = yy[te], p = p_te)
      }
    }
    pred <- data.table::rbindlist(oof)
    pw <- data.table::dcast(pred, sample ~ seed, value.var = "p")
    P_mat <- as.matrix(pw[match(ids, pw$sample), -1L])
    list(metrics = repeat_average(yy, P_mat, list(c50 = 0.50)), P = P_mat, clinical_counts = table(chosen_clin))
  }

  fs_77 <- eval_fixed(counts77, clin77_df, y77, sample_ids77, k_rna = 2L)
  fs_54_cpg <- NULL; fs_54_nocpg <- NULL
  if (!is.null(beta54) && !is.null(idx54_in_77)) {
    fs_54_cpg <- eval_fixed(counts77[, idx54_in_77, drop = FALSE], clin77_df[idx54_in_77, ],
                            y77[idx54_in_77], sample_ids77[idx54_in_77], k_rna = 1L, beta54, meta54)
    fs_54_nocpg <- eval_fixed(counts77[, idx54_in_77, drop = FALSE], clin77_df[idx54_in_77, ],
                              y77[idx54_in_77], sample_ids77[idx54_in_77], k_rna = 1L, NULL, NULL)
  }
  list(fixed_2rna_1clin_77 = fs_77, fixed_1rna_1cpg_1clin_54 = fs_54_cpg, fixed_1rna_1clin_54 = fs_54_nocpg)
}
