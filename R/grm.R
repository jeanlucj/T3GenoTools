# Relationship-matrix math and marker QC.
#
# The expressions below are copied from BrAPI_pipeline_for_selection/code/grm_utils.R
# and 04_find_genotyping.R deliberately unchanged, so that the pipeline's results
# can be reproduced exactly (ridge_order = "ridge_first").

#' VanRaden genomic relationship matrix
#'
#' From a 0/1/2 dosage matrix with no missing values.
#'
#' @param M Accessions x markers dosage matrix, complete.
#' @param ridge Added to the diagonal. The default `1e-6` nudges the matrix to
#'   positive-definite; `0` returns the raw VanRaden matrix.
#' @return An accessions x accessions matrix.
#' @export
vanraden_grm <- function(M, ridge = 1e-6) {
  if (anyNA(M)) stop("vanraden_grm() needs a complete matrix; impute first.", call. = FALSE)
  if (any(M < 0)) stop("negative dosage: expected 0/1/2 coding.", call. = FALSE)
  p <- colMeans(M) / 2
  W <- sweep(M, 2, 2 * p, "-")
  G <- tcrossprod(W) / (2 * sum(p * (1 - p)))
  if (ridge > 0) G <- G + diag(ridge, nrow(G))
  G
}

#' Standardize a relationship matrix to a unit mean diagonal
#'
#' The form the EM combiner expects for its partial covariances.
#'
#' @param G A relationship matrix.
#' @return `G / mean(diag(G))`.
#' @export
standardize_grm <- function(G) G / mean(diag(G))

#' Effective number of independent samples behind a relationship matrix
#'
#' Galwey (2009)'s effective number of independent tests,
#' \eqn{(\sum \sqrt{\lambda})^2 / \sum \lambda} over the positive eigenvalues.
#' Scale-invariant and bounded by the rank. It sets each marker GRM's EM degrees
#' of freedom: markers are in linkage disequilibrium, so a raw accession count
#' overstates the independent information a panel carries.
#'
#' @param G A symmetric relationship matrix.
#' @return A number >= 1.
#' @export
effective_n <- function(G) {
  lambda <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
  lambda <- lambda[lambda > 1e-8]
  if (length(lambda) < 1) return(1)
  (sum(sqrt(lambda)))^2 / sum(lambda)
}

#' Turn effective sample sizes into EM degrees of freedom
#'
#' Keeps the panels' ordering but re-centres the values on `mean_df` and caps
#' their spread at `sd_df` (the lesser of `sd_df` and the observed spread), so the
#' absolute weight of marker panels against pedigree stays under explicit
#' control instead of being set by eigenvalue spectra. Only the *ratios* between
#' panels matter to the EM; the common scale cancels. Floored at 1.
#'
#' @param m_eff Effective sample sizes, one per marker GRM.
#' @param mean_df Target mean.
#' @param sd_df Maximum standard deviation.
#' @return Numeric vector the length of `m_eff`.
#' @export
center_dfs <- function(m_eff, mean_df, sd_df) {
  if (length(m_eff) <= 1) return(rep(mean_df, length(m_eff)))
  obs_sd <- stats::sd(m_eff)
  if (!is.finite(obs_sd) || obs_sd == 0) return(rep(mean_df, length(m_eff)))
  z <- (m_eff - mean(m_eff)) / obs_sd
  pmax(mean_df + z * min(sd_df, obs_sd), 1)
}

#' Finish a per-source relationship matrix
#'
#' Builds the VanRaden matrix on the whole panel `dosage`, restricts it to
#' `keep`, standardizes it, and applies the ridge in the order `cfg$ridge_order`
#' asks for:
#'
#' * `"ridge_first"` -- `ridge` is added to the raw matrix and the result is
#'   standardized, so the effective ridge is `ridge / mean(diag(G))`, and the
#'   effective sample size is measured on the ridged matrix. This is what
#'   `BrAPI_pipeline_for_selection` does.
#' * `"standardize_first"` -- the matrix is standardized, its effective sample
#'   size measured, and only then `max(ridge, 1e-6)` is added, so the ridge is
#'   exact relative to a unit diagonal and cannot move the degrees of freedom.
#'   `dev/EM_COMBINE_COMPARISON.md` in the optimizer calls this "the cleaner
#'   definition".
#'
#' @param dosage Complete panel dosage matrix.
#' @param keep Accessions to keep.
#' @param cfg A [geno_config()].
#' @return `list(grm, m_eff)`, or `NULL` when fewer than two of `keep` survive.
#' @export
finalize_grm <- function(dosage, keep, cfg) {
  if (cfg$ridge_order == "ridge_first") {
    G    <- vanraden_grm(dosage, ridge = cfg$ridge)
    keep <- intersect(keep, rownames(G))
    if (length(keep) < 2) return(NULL)
    grm <- standardize_grm(G[keep, keep, drop = FALSE])
    return(list(grm = grm, m_eff = effective_n(grm)))
  }
  G    <- vanraden_grm(dosage, ridge = 0)
  keep <- intersect(keep, rownames(G))
  if (length(keep) < 2) return(NULL)
  S     <- standardize_grm(G[keep, keep, drop = FALSE])
  m_eff <- effective_n(S)
  diag(S) <- diag(S) + max(cfg$ridge, 1e-6)
  list(grm = S, m_eff = m_eff)
}

#' Fill missing dosages with the marker mean
#'
#' @param M Dosage matrix with missing values.
#' @return `M` with every `NA` replaced by its column mean.
#' @export
mean_impute <- function(M) {
  cm <- colMeans(M, na.rm = TRUE)
  na <- which(is.na(M), arr.ind = TRUE)
  if (nrow(na) > 0) M[na] <- cm[na[, "col"]]
  M
}

#' Impute missing dosages with per-marker elastic nets
#'
#' Each incomplete marker is regressed (`glmnet::cv.glmnet`) on the `n_pred`
#' markers most correlated with it, markers taken in order of increasing
#' missingness. Written by Jean-Luc Jannink; hardened when it was wired into the
#' oat pipeline:
#'
#' * each marker is fitted inside its own `tryCatch` and falls back to its mean,
#'   so one degenerate column (a near-monomorphic marker whose CV fold is
#'   constant) cannot abort the rest -- the previous version silently returned a
#'   purely mean-imputed matrix;
#' * CV folds are assigned deterministically, so the result is reproducible;
#' * predictor correlations are one BLAS cross-product on a pre-standardized
#'   matrix rather than a pairwise `cov()` per column, which took about 40
#'   minutes on a 17k-marker panel.
#'
#' Meant for a reasonably large panel (see `panel_min` in [geno_config()]).
#'
#' @param matNA Dosage matrix with missing values.
#' @param nfolds CV folds.
#' @param n_pred Predictor markers per regression.
#' @param cfg Optional [geno_config()], for progress reporting.
#' @param label Progress-bar label prefix.
#' @return A complete matrix of the same shape. Imputed values are real
#'   numbers, clamped to each marker's observed range.
#' @export
impute_glmnet <- function(matNA, nfolds = 5, n_pred = 60, cfg = NULL, label = NULL) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("impute_glmnet() needs the glmnet package.", call. = FALSE)
  }
  cv_lambda <- exp(-(2:11))
  mat_no_na <- mean_impute(matNA)
  n_pred    <- min(n_pred, round(ncol(matNA) * 0.5))
  sum_is_na <- apply(matNA, 2, function(v) sum(is.na(v)))
  impute_order <- order(sum_is_na)
  impute_order <- impute_order[sum_is_na[impute_order] > 0]

  # Standardize once so predictor correlations are a single cross-product below.
  # Constant columns are zeroed so they are never selected (instead of NaN).
  n   <- nrow(mat_no_na)
  ctr <- colMeans(mat_no_na)
  zc  <- sweep(mat_no_na, 2, ctr, "-")
  sdv <- sqrt(colSums(zc^2) / max(n - 1, 1))
  zsc <- sweep(zc, 2, ifelse(sdv > 0, sdv, 1), "/")
  zsc[, sdv == 0] <- 0

  n_glm <- 0L; n_fallback <- 0L
  pb <- .pb_start(cfg, length(impute_order),
                  paste0(if (!is.null(label)) paste0(label, ": ") else "",
                         "imputing markers"))
  tick_every <- max(1L, length(impute_order) %/% 200L)
  done <- 0L
  for (k in impute_order) {
    done <- done + 1L
    if (done %% tick_every == 0L) .pb_tick(pb, inc = tick_every)
    is_na <- is.na(matNA[, k])
    if (stats::sd(matNA[, k], na.rm = TRUE) == 0) {   # monomorphic among observed
      mat_no_na[is_na, k] <- matNA[which(!is_na)[1], k]
      next
    }
    n_obs     <- sum(!is_na)
    foldid    <- rep_len(seq_len(min(nfolds, n_obs)), n_obs)
    var_range <- range(matNA[, k], na.rm = TRUE)
    ok <- tryCatch({
      cor_mrk  <- abs(as.numeric(crossprod(zsc[, k], zsc)) / max(n - 1, 1))
      pred_mrk <- setdiff(order(cor_mrk, decreasing = TRUE)[1:n_pred], k)
      cv   <- glmnet::cv.glmnet(x = mat_no_na[!is_na, pred_mrk], y = matNA[!is_na, k],
                                foldid = foldid, lambda = cv_lambda)
      pred <- stats::predict(cv, s = "lambda.min",
                             newx = mat_no_na[is_na, pred_mrk, drop = FALSE])
      pred[pred < var_range[1]] <- var_range[1]
      pred[pred > var_range[2]] <- var_range[2]
      mat_no_na[is_na, k] <- pred
      TRUE
    }, error = function(e) FALSE)
    if (ok) n_glm <- n_glm + 1L else n_fallback <- n_fallback + 1L
  }
  .pb_done(pb)
  if (n_fallback > 0) {
    message(sprintf("  glmnet impute: %d markers fit, %d fell back to mean ",
                    n_glm, n_fallback),
            "(near-monomorphic / degenerate CV).")
  }
  mat_no_na
}

#' Marker quality control and imputation
#'
#' Drops high-missing markers, then high-missing accessions, then low-MAF
#' markers, then fills what is left. Markers go **before** accessions on
#' purpose: when projects use different genome annotations, a merge leaves every
#' accession about half missing, and dropping the minority-annotation markers
#' first is what makes the accessions look complete again.
#'
#' @param M Dosage matrix.
#' @param cfg A [geno_config()] (`max_missing`, `min_maf`, `impute`).
#' @param label Progress label.
#' @return A complete dosage matrix.
#' @export
qc_markers <- function(M, cfg, label = NULL) {
  .check_cfg(cfg)
  n_mar0 <- ncol(M); n_acc0 <- nrow(M)
  M <- M[, colMeans(is.na(M)) <= cfg$max_missing, drop = FALSE]
  M <- M[rowMeans(is.na(M)) <= cfg$max_missing, , drop = FALSE]
  af  <- colMeans(M, na.rm = TRUE) / 2
  maf <- pmin(af, 1 - af)
  M <- M[, !is.na(maf) & maf >= cfg$min_maf, drop = FALSE]
  .note(cfg, "  QC: ", n_mar0, " -> ", ncol(M), " markers, ",
        n_acc0, " -> ", nrow(M), " accessions")
  if (!anyNA(M)) return(M)
  switch(cfg$impute,
         glmnet = impute_glmnet(M, cfg = cfg, label = label),
         mean   = mean_impute(M))
}

#' Merge dosage matrices
#'
#' Union of markers, row-bind of accessions; a repeated accession keeps its
#' first occurrence. Refuses to merge matrices whose markers are named by
#' different schemes (see `marker_key` in [vcf_to_dosage()]): that is exactly
#' the merge that doubles the marker set and halves every accession.
#'
#' @param mats List of dosage matrices.
#' @return One dosage matrix.
#' @export
merge_dosage <- function(mats) {
  keys <- unique(unlist(lapply(mats, attr, "marker_key")))
  if (length(keys) > 1) {
    stop("merge_dosage(): cannot merge matrices with different marker_key ",
         "schemes (", paste(keys, collapse = ", "), ").", call. = FALSE)
  }
  if (length(mats) == 1) return(mats[[1]])
  all_markers <- unique(unlist(lapply(mats, colnames)))
  aligned <- lapply(mats, function(m) {
    full <- matrix(NA_real_, nrow(m), length(all_markers),
                   dimnames = list(rownames(m), all_markers))
    full[, colnames(m)] <- m
    full
  })
  M <- do.call(rbind, aligned)
  M <- M[!duplicated(rownames(M)), , drop = FALSE]
  if (length(keys)) attr(M, "marker_key") <- keys
  M
}
