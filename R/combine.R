# The Wishart-EM covariance combiner (Akdemir), and combining partial
# relationship matrices into one.
#
# Before this package the algorithm existed in four drifting copies
# (T3BrapiHelpers, T3Predictathon2026, BrAPI_pipeline_for_selection,
# rshiny-covcomb), and T3Predictathon2026's optimizer/dev/EM_COMBINE_COMPARISON.md
# measured two of them 1.23e-3 apart at tol = 1e-12. This is the one copy. It
# resolves that audit as follows:
#
#   * E-step regularization: psi_aa + diag(eps) before solve(), eps = 1e-5 by
#     default. The unregularized version throws "system is computationally
#     singular" on a rank-deficient partial, and it is the one place a caller
#     cannot regularize from outside. eps = 0 reproduces T3BrapiHelpers exactly.
#   * M-step: expectations are accumulated one at a time, never held as a list of
#     n_vars x n_vars matrices -- the memory hot spot of the list version. The two
#     sum the same terms in the same order, so they agree to the last bit.
#   * The index convention: the engine takes 0-based indices and sizes psi as
#     max(index) + 1. Callers have always passed 1-based match() results, which
#     leaves a phantom variable at position 1 that never couples to anything and
#     that every caller had to remember to drop with psi[-1, -1].
#     combine_covariances() takes NAMED matrices and does that bookkeeping itself.
#     It keeps the 1-based convention internally, on purpose: the phantom is inert,
#     and keeping it keeps the arithmetic -- and so the results -- identical to
#     every existing caller's.

#' Control settings for the EM combiner
#'
#' @param max_iter Maximum EM iterations.
#' @param tol Stop when no element of the estimate moves by more than this.
#' @param eps Ridge added to the observed block before it is inverted in the
#'   E-step. `0` reproduces `T3BrapiHelpers::covariance_combiner()`; `1e-5`
#'   reproduces the copy in `BrAPI_pipeline_for_selection`.
#' @param loglik_eps Ridge used when evaluating the log-likelihood. Affects only
#'   `loglik_path`, never the estimate.
#' @param track_loglik Record the log-likelihood at each iteration.
#' @param symmetrize Return `(G + t(G)) / 2`, removing floating-point asymmetry
#'   (used by [combine_covariances()]).
#' @param progress Show a progress bar over the iterations.
#' @return An object of class `covcomb_control`.
#' @export
covcomb_control <- function(max_iter = 100, tol = 1e-6, eps = 1e-5, loglik_eps = 1e-6,
                            track_loglik = TRUE, symmetrize = TRUE, progress = FALSE) {
  structure(list(max_iter = as.numeric(max_iter), tol = as.numeric(tol),
                 eps = as.numeric(eps), loglik_eps = as.numeric(loglik_eps),
                 track_loglik = isTRUE(track_loglik), symmetrize = isTRUE(symmetrize),
                 progress = isTRUE(progress)),
            class = "covcomb_control")
}

#' @export
format.covcomb_control <- function(x, ...) {
  sprintf("max_iter=%g tol=%g eps=%g loglik_eps=%g symmetrize=%s",
          x$max_iter, x$tol, x$eps, x$loglik_eps, x$symmetrize)
}

#' @export
print.covcomb_control <- function(x, ...) {
  cat("<covcomb_control>", format(x), "\n")
  invisible(x)
}

.covcomb_init_psi <- function(partial_covs, var_indices, n_vars) {
  psi <- diag(n_vars)
  for (i in 0:(n_vars - 1)) {
    variances <- numeric(0)
    for (j in seq_along(partial_covs)) {
      cov <- partial_covs[[j]]
      idx <- var_indices[[j]]
      if (i %in% idx) {
        i_local <- match(i, idx) - 1
        variances <- c(variances, cov[i_local + 1, i_local + 1])
      }
    }
    if (length(variances) > 0) psi[i + 1, i + 1] <- mean(variances)
  }
  psi
}

.covcomb_expectation <- function(ya, psi, obs_idx, missing_idx, eps) {
  obs_idx_r     <- obs_idx + 1
  missing_idx_r <- missing_idx + 1
  n_total <- nrow(psi)
  result  <- matrix(0, nrow = n_total, ncol = n_total)
  if (length(missing_idx) == 0) {
    result[obs_idx_r, obs_idx_r] <- ya
    return(result)
  }
  psi_aa <- psi[obs_idx_r, obs_idx_r, drop = FALSE]
  if (eps > 0) psi_aa <- psi_aa + diag(eps, nrow(psi_aa))
  psi_ab <- psi[obs_idx_r, missing_idx_r, drop = FALSE]
  psi_bb <- psi[missing_idx_r, missing_idx_r, drop = FALSE]
  psi_aa_inv <- solve(psi_aa)
  b_matrix   <- t(psi_ab) %*% psi_aa_inv
  result[obs_idx_r, obs_idx_r] <- ya
  exp_yab <- b_matrix %*% ya
  result[missing_idx_r, obs_idx_r] <- exp_yab
  result[obs_idx_r, missing_idx_r] <- t(exp_yab)
  result[missing_idx_r, missing_idx_r] <-
    psi_bb - b_matrix %*% psi_ab + b_matrix %*% ya %*% t(b_matrix)
  result
}

.covcomb_loglik <- function(psi, partial_covs, var_indices, degrees_freedom, loglik_eps) {
  log_lik <- 0.0
  for (i in seq_along(partial_covs)) {
    ya    <- partial_covs[[i]]
    idx_r <- var_indices[[i]] + 1
    nu    <- degrees_freedom[i]
    psi_subset <- psi[idx_r, idx_r, drop = FALSE]
    if (loglik_eps > 0) psi_subset <- psi_subset + diag(loglik_eps, length(idx_r))
    eig <- try(eigen(psi_subset, symmetric = TRUE, only.values = TRUE)$values, silent = TRUE)
    if (inherits(eig, "try-error") || any(eig <= 0)) return(-Inf)
    logdet_psi <- sum(log(eig))
    trace_term <- sum(diag(solve(psi_subset) %*% ya))
    log_lik <- log_lik - 0.5 * nu * (logdet_psi + trace_term)
  }
  log_lik
}

.matrix_to_vector_idx <- function(i, j) {
  if (i < j) { tmp <- i; i <- j; j <- tmp }
  i * (i + 1) / 2 + j
}

# Sandwich estimate of the sampling covariance of psi. The quadruple loop is
# O(n_vars^4): usable to a few tens of variables, not for a GRM.
.covcomb_sampling_cov <- function(psi, partial_covs, var_indices, degrees_freedom, eps) {
  n_vars <- nrow(psi)
  if (n_vars > 60) {
    stop("sampling covariance is O(n^4) and refused above 60 variables (got ",
         n_vars, ").", call. = FALSE)
  }
  n_params <- n_vars * (n_vars + 1) / 2
  information <- matrix(0, nrow = n_params, ncol = n_params)
  score_cov   <- matrix(0, nrow = n_params, ncol = n_params)
  psi_inv <- solve(psi)
  for (i in seq_along(partial_covs)) {
    idx <- var_indices[[i]]
    nu  <- degrees_freedom[i]
    missing_idx <- setdiff(0:(n_vars - 1), idx)
    exp_y <- .covcomb_expectation(partial_covs[[i]], psi, idx, missing_idx, eps)
    score <- exp_y - psi
    score_vec <- numeric(n_params)
    for (i_idx in 0:(n_vars - 1)) {
      for (j_idx in 0:i_idx) {
        score_vec[.matrix_to_vector_idx(i_idx, j_idx) + 1] <- score[i_idx + 1, j_idx + 1]
      }
    }
    score_cov <- score_cov + nu * tcrossprod(score_vec)
    for (i_idx in 0:(n_vars - 1)) {
      for (j_idx in 0:i_idx) {
        idx1 <- .matrix_to_vector_idx(i_idx, j_idx) + 1
        for (k_idx in 0:(n_vars - 1)) {
          for (l_idx in 0:k_idx) {
            idx2 <- .matrix_to_vector_idx(k_idx, l_idx) + 1
            information[idx1, idx2] <- information[idx1, idx2] + nu * (
              psi_inv[i_idx + 1, k_idx + 1] * psi_inv[j_idx + 1, l_idx + 1] +
                psi_inv[i_idx + 1, l_idx + 1] * psi_inv[j_idx + 1, k_idx + 1])
          }
        }
      }
    }
  }
  info_inv <- solve(information)
  info_inv %*% score_cov %*% t(info_inv)
}

#' Wishart-EM covariance combiner (low-level)
#'
#' Combines partially observed covariance matrices into one. This is the
#' faithful port, with the historical interface: `var_indices` are
#' **0-based**, and the result is sized `max(unlist(var_indices)) + 1`. Most
#' callers want [combine_covariances()], which takes named matrices and does
#' the index bookkeeping.
#'
#' @param partial_covs List of partial covariance matrices.
#' @param var_indices List of 0-based variable indices, one per matrix.
#' @param degrees_freedom Weight of each matrix (default 100 each). Only the
#'   ratios matter.
#' @param max_iter,tol,track_loglik See [covcomb_control()].
#' @param calc_sampling_cov Also compute the sampling covariance of the result.
#' @param eps,loglik_eps See [covcomb_control()]. `eps = 0, loglik_eps = 0`
#'   reproduces `T3BrapiHelpers::covariance_combiner()` exactly.
#' @param progress Show a progress bar.
#' @return `list(psi, sampling_cov, loglik_path, iterations)`.
#' @examples
#' cov1 <- matrix(c(1.0, 0.5, 0.5, 2.0), nrow = 2)
#' cov2 <- matrix(c(1.5, 0.3, 0.3, 1.8), nrow = 2)
#' res <- covariance_combiner(list(cov1, cov2), list(c(0, 1), c(1, 2)))
#' res$psi
#' @export
covariance_combiner <- function(partial_covs, var_indices, degrees_freedom = NULL,
                                max_iter = 100, tol = 1e-6, track_loglik = TRUE,
                                calc_sampling_cov = FALSE,
                                eps = 1e-5, loglik_eps = 1e-6, progress = FALSE) {
  if (length(partial_covs) == 0 || length(var_indices) == 0) {
    stop("Empty input provided", call. = FALSE)
  }
  if (length(partial_covs) != length(var_indices)) {
    stop("Mismatched lengths: number of covariance matrices must match number of index sets",
         call. = FALSE)
  }
  n_vars <- max(unlist(var_indices)) + 1
  if (is.null(degrees_freedom)) degrees_freedom <- rep(100, length(partial_covs))
  if (length(degrees_freedom) != length(partial_covs)) {
    stop("Length of degrees_freedom must match number of matrices", call. = FALSE)
  }

  loglik_path <- if (track_loglik) numeric(0) else NULL
  psi <- .covcomb_init_psi(partial_covs, var_indices, n_vars)
  if (track_loglik) {
    loglik_path <- c(loglik_path, .covcomb_loglik(psi, partial_covs, var_indices,
                                                  degrees_freedom, loglik_eps))
  }
  pb <- if (isTRUE(progress)) {
    cli::cli_progress_bar("EM combine", total = max_iter, .envir = environment())
  }
  total_nu <- sum(degrees_freedom)
  iterations <- 0L
  for (iter in seq_len(max_iter)) {
    iterations <- iter
    if (!is.null(pb)) cli::cli_progress_update(id = pb, .envir = environment())
    psi_old <- psi
    psi_sum <- matrix(0, nrow = n_vars, ncol = n_vars)
    for (i in seq_along(partial_covs)) {
      idx <- var_indices[[i]]
      missing_idx <- setdiff(0:(n_vars - 1), idx)
      exp_y <- .covcomb_expectation(partial_covs[[i]], psi, idx, missing_idx, eps)
      psi_sum <- psi_sum + degrees_freedom[i] * exp_y
    }
    psi <- psi_sum / total_nu
    if (track_loglik) {
      loglik_path <- c(loglik_path, .covcomb_loglik(psi, partial_covs, var_indices,
                                                    degrees_freedom, loglik_eps))
    }
    if (max(abs(psi - psi_old)) < tol) break
  }
  if (!is.null(pb)) cli::cli_progress_done(id = pb, .envir = environment())

  sampling_cov <- NULL
  if (calc_sampling_cov) {
    sampling_cov <- tryCatch(
      .covcomb_sampling_cov(psi, partial_covs, var_indices, degrees_freedom, eps),
      error = function(e) {
        warning("Error computing sampling covariance: ", conditionMessage(e), call. = FALSE)
        NULL
      })
  }
  list(psi = psi, sampling_cov = sampling_cov, loglik_path = loglik_path,
       iterations = iterations)
}

#' Combine named partial covariance matrices
#'
#' Each matrix must carry row and column names. The result covers the union of
#' those names, in order of first appearance.
#'
#' @param partials A list of named square matrices.
#' @param degrees_freedom Weight of each (see [center_dfs()]); default 100 each.
#' @param control A [covcomb_control()].
#' @return A matrix named by the union of the partials' names. A single partial
#'   is returned unchanged.
#' @examples
#' a <- matrix(c(1, .5, .5, 1), 2, dimnames = list(c("x", "y"), c("x", "y")))
#' b <- matrix(c(1, .4, .4, 1), 2, dimnames = list(c("y", "z"), c("y", "z")))
#' combine_covariances(list(a, b))
#' @export
combine_covariances <- function(partials, degrees_freedom = NULL,
                                control = covcomb_control()) {
  if (!length(partials)) stop("no partials to combine", call. = FALSE)
  if (any(vapply(partials, function(g) is.null(colnames(g)), logical(1)))) {
    stop("every partial needs row and column names", call. = FALSE)
  }
  if (length(partials) == 1L) return(partials[[1]])
  # These three expressions are BrAPI_pipeline_for_selection's, verbatim, so its
  # cached results can be reproduced to the bit.
  combined_names <- unique(unlist(lapply(partials, colnames)))
  var_indices <- lapply(partials, function(g) match(colnames(g), combined_names))
  res <- covariance_combiner(partials, var_indices, degrees_freedom,
                             max_iter = control$max_iter, tol = control$tol,
                             track_loglik = control$track_loglik,
                             eps = control$eps, loglik_eps = control$loglik_eps,
                             progress = control$progress)
  G <- res$psi[-1, -1]                       # the inert phantom variable
  if (control$symmetrize) G <- (G + t(G)) / 2
  rownames(G) <- colnames(G) <- combined_names
  G
}
