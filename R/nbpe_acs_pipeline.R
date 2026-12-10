# =============================================================================
# NBPEACS (v1.0.0): Unified R Pipeline for Repeated Nested CV, Model Evaluation,
# and Locked MMP8 + NEBL + eGFR Scoring (Cell Reports Medicine)
# =============================================================================


# -----------------------------------------------------------------------------
# SECTION 1: REPEATED NESTED CROSS-VALIDATION (LASSO-FIRTH)
# -----------------------------------------------------------------------------
# Core leakage-controlled repeated stratified nested CV routines for the NBPE-ACS study
# Accepts pre-harmonized user matrices; cohort-specific ingestion wrappers are
# maintained under controlled institutional access.

suppressPackageStartupMessages({
  library(data.table)
  library(glmnet)
  library(logistf)
})

OUTER_SEEDS <- c(42L, 123L, 999L, 2024L, 31415L)
PENALTY_GRID <- c(1, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01)
CLIN6_VARS <- c("Age", "Diabetes", "Smoking", "Hb", "eGFR", "LAD")
YAMAMOTO5_VARS <- c("Age", "Diabetes", "Hb", "eGFR", "LAD")

safe_prob <- function(x) pmin(pmax(as.numeric(x), 1e-6), 1 - 1e-6)

stratified_folds <- function(y, k = 5L, seed = 42L) {
  set.seed(seed)
  out <- integer(length(y))
  for (lev in sort(unique(y))) {
    idx <- sample(which(y == lev))
    out[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  out
}

greedy_corr_prune <- function(x, ordered_features, cutoff = 0.50) {
  if (length(ordered_features) <= 1L) return(ordered_features)
  kept <- character()
  for (feature in ordered_features) {
    if (!length(kept)) {
      kept <- feature
    } else {
      cors <- suppressWarnings(cor(x[, feature], x[, kept, drop = FALSE], use = "pairwise.complete.obs"))
      if (all(is.na(cors) | abs(cors) <= cutoff)) kept <- c(kept, feature)
    }
  }
  kept
}

robust_firth <- function(df) {
  fit <- try(logistf(y ~ ., data = df, pl = FALSE, control = logistf.control(maxit = 1000, maxstep = 5)), silent = TRUE)
  if (!inherits(fit, "try-error")) {
    limits <- unlist(fit$control[c("lconv", "gconv", "xconv")])
    if (all(is.finite(fit$conv)) && all(abs(fit$conv) <= limits * 1.1)) {
      return(coef(fit))
    }
  }
  X <- model.matrix(~., df[, -1L, drop = FALSE])
  yy <- df$y
  firth_pll <- function(b) {
    eta <- drop(X %*% b); p <- plogis(eta); w <- p * (1 - p)
    ld <- determinant(crossprod(X, X * w), logarithm = TRUE)$modulus
    sum(yy * plogis(eta, log.p = TRUE) + (1 - yy) * plogis(-eta, log.p = TRUE)) + 0.5 * as.numeric(ld)
  }
  firth_grad <- function(b) {
    p <- plogis(drop(X %*% b)); w <- p * (1 - p)
    Xw <- X * sqrt(w); h <- rowSums((Xw %*% solve(crossprod(Xw))) * Xw)
    drop(crossprod(X, yy - p + h * (0.5 - p)))
  }
  f2 <- suppressWarnings(logistf(y ~ ., data = df, pl = FALSE, control = logistf.control(maxit = 5000, maxstep = 0.5, maxhs = 100)))
  o <- optim(coef(f2), firth_pll, firth_grad, method = "BFGS", control = list(fnscale = -1, maxit = 20000, reltol = 1e-15))
  setNames(o$par, names(coef(f2)))
}

fit_lasso_firth_grid <- function(x_train, x_test, yy, max_predictors = 3L, grid = PENALTY_GRID) {
  baseline <- (sum(yy) + 0.5) / (length(yy) + 1)
  valid <- if (ncol(x_train)) apply(x_train, 2L, function(v) is.finite(sd(v)) && sd(v) > 0) else logical()
  x <- x_train[, valid, drop = FALSE]
  xt <- x_test[, valid, drop = FALSE]
  empty_res <- function(status) list(
    p = rep(baseline, nrow(xt)), selected = character(), status = status,
    lambda = NA_real_, applied_ratio = NA_real_, coef = numeric(), mu = numeric(), sd = numeric(), intercept = qlogis(baseline)
  )
  if (!ncol(x)) return(rep(list(empty_res("intercept_no_candidates")), length(grid)))
  real_names <- colnames(x)
  if (ncol(x) == 1L) {
    x <- cbind(x, COMPUTATIONAL_ZERO = 0)
    xt <- cbind(xt, COMPUTATIONAL_ZERO = 0)
  }
  path0 <- glmnet(x, yy, family = "binomial", alpha = 1, standardize = TRUE)
  lmmax <- max(path0$lambda)
  path <- glmnet(x, yy, family = "binomial", alpha = 1, standardize = TRUE, lambda = lmmax * grid)
  beta <- as.matrix(path$beta)
  beta[abs(beta) <= 1e-8] <- 0
  nz <- colSums(beta != 0)
  lapply(seq_along(grid), function(g) {
    allowed <- which(seq_along(grid) <= g & nz <= max_predictors)
    a <- if (length(allowed)) max(allowed) else 1L
    selected <- intersect(rownames(beta)[beta[, a] != 0], real_names)
    if (!length(selected)) {
      out <- empty_res("intercept_penalty")
      out$lambda <- path$lambda[a]; out$applied_ratio <- grid[a]
      return(out)
    }
    xs <- x[, selected, drop = FALSE]; ts <- xt[, selected, drop = FALSE]
    mu <- colMeans(xs); ss <- apply(xs, 2L, sd)
    xs <- sweep(sweep(xs, 2L, mu, "-"), 2L, ss, "/")
    ts <- sweep(sweep(ts, 2L, mu, "-"), 2L, ss, "/")
    dn <- paste0("F", seq_along(selected)); colnames(xs) <- colnames(ts) <- dn
    cf <- robust_firth(data.frame(y = yy, xs))
    p <- safe_prob(plogis(as.numeric(model.matrix(~., as.data.frame(ts)) %*% cf)))
    list(p = p, selected = selected, status = "lasso_firth", lambda = path$lambda[a],
         applied_ratio = grid[a], coef = setNames(as.numeric(cf[-1L]), selected),
         mu = mu, sd = ss, intercept = unname(cf[1L]))
  })
}

tune_inner_cv <- function(fold_mats, y_tr_list, y_val_list, loss = c("logloss", "brier"), grid = PENALTY_GRID) {
  loss <- match.arg(loss)
  K <- length(fold_mats)
  losses <- matrix(NA_real_, K, length(grid))
  for (k in seq_len(K)) {
    fitted <- fit_lasso_firth_grid(fold_mats[[k]]$x_train, fold_mats[[k]]$x_val, y_tr_list[[k]], grid = grid)
    for (g in seq_along(grid)) {
      pp <- fitted[[g]]$p
      yv <- y_val_list[[k]]
      losses[k, g] <- if (loss == "logloss") mean(-yv * log(pp) - (1 - yv) * log(1 - pp)) else mean((pp - yv)^2)
    }
  }
  av <- colMeans(losses)
  se <- apply(losses, 2L, sd) / sqrt(K)
  best <- which.min(av)
  chosen <- min(which(av <= av[best] + se[best] + 1e-12))
  list(chosen = chosen, ratio = grid[chosen], mean_loss = av, se_loss = se)
}

select_clinical_inner_brier <- function(rna_tr_list, rna_te_list, clin_tr_df, clin_te_df, y_tr_vec, inner_folds,
                                        clin_candidates = CLIN6_VARS) {
  # Strictly inside outer training fold: select 1 of 6 clinical variables by pooled 3-fold inner Brier score
  in_preds <- setNames(lapply(clin_candidates, function(v) numeric(length(y_tr_vec))), clin_candidates)
  for (h in sort(unique(inner_folds))) {
    tri <- inner_folds != h; tei <- inner_folds == h
    for (cv in clin_candidates) {
      Xtr <- cbind(rna_tr_list[[as.character(h)]], clin = clin_tr_df[tri, cv])
      Xte <- cbind(rna_te_list[[as.character(h)]], clin = clin_te_df[tei, cv])
      mu <- colMeans(Xtr); s <- apply(Xtr, 2L, sd); s[!is.finite(s) | s < 1e-8] <- 1
      df_fit <- data.frame(y = y_tr_vec[tri], scale(Xtr, center = mu, scale = s))
      cf <- robust_firth(df_fit)
      in_preds[[cv]][tei] <- safe_prob(plogis(cf[1L] + drop(scale(Xte, center = mu, scale = s) %*% cf[-1L])))
    }
  }
  briers <- vapply(clin_candidates, function(cv) mean((y_tr_vec - in_preds[[cv]]) ^ 2), numeric(1L))
  clin_candidates[which(briers <= min(briers) + 1e-12)[1L]]
}


# -----------------------------------------------------------------------------
# SECTION 2: DISCRIMINATION, CALIBRATION & DCA METRICS
# -----------------------------------------------------------------------------
# Metric helpers (repeat-averaged metrics, stratified patient bootstrap keeping all repeated scores
# of a patient together, averaged ROC paths, tercile calibration bins).
suppressPackageStartupMessages({library(data.table); library(pROC)})
rank_auc <- function(y, p) {
  a <- sum(y); b <- length(y) - a
  if (a * b == 0L) return(NA_real_)
  (sum(rank(p)[y == 1L]) - a * (a + 1) / 2) / (a * b)
}
safe_divide <- function(x, n) if (n == 0) NA_real_ else x / n
mean_defined <- function(x) if (all(!is.finite(x))) NA_real_ else mean(x[is.finite(x)])
interval <- function(x) if (all(!is.finite(x))) c(NA_real_, NA_real_) else unname(quantile(x[is.finite(x)], c(.025, .975), names = FALSE))
cls_metrics <- function(y, p, t) {
  tp <- sum(y == 1L & p >= t); fp <- sum(y == 0L & p >= t); tn <- sum(y == 0L & p < t); fn <- sum(y == 1L & p < t)
  c(sens = safe_divide(tp, tp + fn), spec = safe_divide(tn, tn + fp), ppv = safe_divide(tp, tp + fp),
    npv = safe_divide(tn, tn + fn), f1 = safe_divide(2 * tp, 2 * tp + fp + fn), acc = (tp + tn) / length(y))
}
cal_fit <- function(y, p) {
  intercept <- slope <- NA_real_
  if (sum(y) > 0 && sum(y) < length(y)) {
    lp <- qlogis(pmin(pmax(p, 1e-12), 1 - 1e-12))
    x1 <- suppressWarnings(glm.fit(matrix(1, length(lp), 1L), y, family = binomial(), offset = lp))
    x2 <- suppressWarnings(glm.fit(cbind(1, lp), y, family = binomial()))
    if (x1$converged && all(is.finite(x1$coefficients))) intercept <- x1$coefficients[1L]
    if (x2$converged && !x2$boundary && all(is.finite(x2$coefficients))) slope <- x2$coefficients[2L]
  }
  c(cal_intercept = unname(intercept), cal_slope = unname(slope))
}
METRIC_NAMES <- function(cuts) c("auc", "brier", "cal_intercept", "cal_slope", "citl",
  unlist(lapply(names(cuts), function(k) paste0(c("sens", "spec", "ppv", "npv", "f1", "acc"), "_", k))))
all_metrics <- function(y, p, cuts, calibration = TRUE) {
  cm <- if (calibration) cal_fit(y, p) else c(cal_intercept = NA_real_, cal_slope = NA_real_)
  c(auc = rank_auc(y, p), brier = mean((y - p)^2), cm, citl = mean(p) - mean(y),
    unlist(lapply(names(cuts), function(k) setNames(cls_metrics(y, p, cuts[[k]]), paste0(c("sens", "spec", "ppv", "npv", "f1", "acc"), "_", k)))))
}
repeat_average <- function(y, P, cuts, calibration = TRUE) {
  z <- vapply(seq_len(ncol(P)), function(j) all_metrics(y, P[, j], cuts, calibration), numeric(length(METRIC_NAMES(cuts))))
  setNames(apply(z, 1L, mean_defined), METRIC_NAMES(cuts))
}
boot_indices <- function(y, B, seed) {
  set.seed(seed)
  groups <- list(which(y == 1L), which(y == 0L))
  replicate(B, unlist(lapply(groups, function(idx) idx[sample.int(length(idx), length(idx), replace = TRUE)])))
}
roc_path <- function(y, p) {
  r <- roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)
  data.table(tpr = r$sensitivities, fpr = 1 - r$specificities)[, .(low = min(tpr), high = max(tpr)), by = fpr][order(fpr)]
}
roc_average <- function(paths) {
  nodes <- sort(unique(unlist(lapply(paths, `[[`, "fpr"))))
  ordinates <- lapply(paths, function(g) vapply(nodes, function(x) {
    exact <- match(x, g$fpr)
    if (!is.na(exact)) return(c(g$low[exact], g$high[exact]))
    j <- findInterval(x, g$fpr)
    v <- g$high[j] + (g$low[j + 1L] - g$high[j]) * (x - g$fpr[j]) / (g$fpr[j + 1L] - g$fpr[j])
    c(v, v)
  }, numeric(2L)))
  data.table(fpr = rep(nodes, each = 2L), tpr = as.vector(Reduce(`+`, ordinates) / length(paths)))
}
calibration_bins <- function(y, P, weights, nbins = 3L) {
  cuts <- unique(unname(quantile(P, seq(0, 1, length.out = nbins + 1L), type = 7)))
  if (length(cuts) < 2L) cuts <- c(-Inf, Inf)
  bins <- matrix(as.integer(cut(P, breaks = cuts, include.lowest = TRUE)), nrow(P), ncol(P))
  rbindlist(lapply(seq_len(length(cuts) - 1L), function(k) {
    in_bin <- bins == k; counts <- rowSums(in_bin)
    possible <- drop(crossprod(weights, counts)); cases <- drop(crossprod(weights, counts * y))
    q <- interval(ifelse(possible > 0, cases / possible, NA_real_))
    data.table(bin = k, predicted = mean(P[in_bin]), observed = sum(counts * y) / sum(counts), lo = q[1L], hi = q[2L],
               prediction_rows = sum(counts), unique_patients = sum(counts > 0L))
  }))
}
# decision curve: net benefit per repeat, averaged
nb_matrix <- function(y, P, thresholds) {
  sapply(thresholds, function(t) mean(apply(P, 2, function(p) {
    tp <- sum(p >= t & y == 1L); fp <- sum(p >= t & y == 0L); (tp - fp * t / (1 - t)) / length(y)
  })))
}
ranges_text <- function(th, ok) {
  if (!any(ok)) return("none")
  r <- rle(ok); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  paste(sprintf("%.2f-%.2f", th[starts[r$values]], th[ends[r$values]]), collapse = "; ")
}
wide_P <- function(pred, model_name, patients) {
  w <- dcast(pred[model == model_name], sample ~ seed, value.var = "p")
  w <- w[match(patients, w$sample)]
  stopifnot(!anyNA(w$sample))
  as.matrix(w[, -1])
}


# -----------------------------------------------------------------------------
# SECTION 3: LOCKED MMP8 + NEBL + eGFR SCORING
# -----------------------------------------------------------------------------
# Scoring function for the locked NBPE-ACS qPCR-clinical model (parameters as in Table S3)
# Inputs: data.frame with columns `eGFR` (mL/min/1.73 m2, 2021 CKD-EPI),
# `MMP8_q` (mean ACTB Ct - mean MMP8 Ct), and `NEBL_q` (mean ACTB Ct - mean NEBL Ct).
score_locked_nbpe_acs <- function(newdata) {
  b0   <- 5.992297
  beta <- c(eGFR = 0.073026, MMP8_q = 0.832055, NEBL_q = 1.203341)
  fill <- c(eGFR = 82.58,    MMP8_q = -5.7088,  NEBL_q = -6.9920) # fallback medians (Table S3)
  stopifnot(all(names(beta) %in% names(newdata)))
  lp <- rep(b0, nrow(newdata))
  for (v in names(beta)) {
    x <- as.numeric(newdata[[v]])
    x[!is.finite(x)] <- fill[[v]]
    lp <- lp + beta[[v]] * x
  }
  p <- stats::plogis(lp)
  data.frame(
    linear_predictor = lp,
    prob_PE = p,
    prioritize_OCT_0184 = p >= 0.184,
    pred_conventional_050 = p >= 0.50
  )
}
