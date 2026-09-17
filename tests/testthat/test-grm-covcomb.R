random_partials <- function(seed = 42) {
  withr::with_seed(seed, {
    mk <- function(n, ids) {
      X <- matrix(stats::rnorm(n * 30), n)
      G <- tcrossprod(X) / 30 + diag(1e-6, n)
      G <- G / mean(diag(G))
      dimnames(G) <- list(ids, ids)
      G
    }
    list(mk(12, paste0("a", 1:12)), mk(10, paste0("a", 8:17)), mk(9, paste0("a", 14:22)))
  })
}

test_that("vanraden_grm is square, symmetric, positive on the diagonal", {
  M <- make_dosage(15, 40)
  G <- vanraden_grm(M)
  expect_equal(dim(G), c(15, 15))
  expect_true(isSymmetric(unname(G)))
  expect_true(all(diag(G) > 0))
  expect_equal(rownames(G), rownames(M))
  expect_equal(vanraden_grm(M) - vanraden_grm(M, ridge = 0), diag(1e-6, 15),
               ignore_attr = TRUE)
  M[1, 1] <- NA
  expect_error(vanraden_grm(M), "impute")
})

test_that("standardize_grm sets the mean diagonal to 1", {
  expect_equal(mean(diag(standardize_grm(vanraden_grm(make_dosage(12, 30))))), 1)
})

test_that("effective_n is bounded, scale-invariant and tracks the spectrum", {
  expect_equal(effective_n(diag(5)), 5)
  rank1 <- tcrossprod(1:6); diag(rank1) <- diag(rank1) + 1e-9
  expect_lt(effective_n(rank1), 1.05)
  G <- withr::with_seed(1, crossprod(matrix(stats::rnorm(60), 6, 10)))
  expect_equal(effective_n(G), effective_n(7 * G))
  expect_lte(effective_n(G), nrow(G))
})

test_that("center_dfs re-centres on mean_df and caps the spread", {
  out <- center_dfs(c(20, 25, 30), mean_df = 60, sd_df = 15)
  expect_equal(mean(out), 60)
  expect_equal(stats::sd(out), stats::sd(c(20, 25, 30)))
  expect_equal(order(out), 1:3)
  capped <- center_dfs(c(10, 50, 400), 60, 15)
  expect_equal(c(mean(capped), stats::sd(capped)), c(60, 15))
  expect_equal(center_dfs(42, 60, 15), 60)
  expect_equal(center_dfs(c(7, 7, 7), 60, 15), rep(60, 3))
  expect_true(all(center_dfs(c(1, 2, 1000), 20, 50) > 0))
})

test_that("finalize_grm: ridge_first matches the pipeline's arithmetic exactly", {
  M <- make_dosage(20, 50)
  keep <- paste0("L", c(3, 1, 7, 9))
  cfg <- test_cfg(ridge_order = "ridge_first")
  # The pipeline: .Gmatrix() then std_grm(G[keep, keep]) then .effective_n().
  G <- { p <- colMeans(M) / 2; W <- sweep(M, 2, 2 * p, "-")
         tcrossprod(W) / (2 * sum(p * (1 - p))) + diag(1e-6, nrow(M)) }
  ref <- G[keep, keep] / mean(diag(G[keep, keep]))
  fin <- finalize_grm(M, keep, cfg)
  expect_identical(fin$grm, ref)
  expect_identical(fin$m_eff, effective_n(ref))
})

test_that("finalize_grm: standardize_first puts an exact ridge on a unit diagonal", {
  M <- make_dosage(20, 50)
  keep <- paste0("L", 1:6)
  fin <- finalize_grm(M, keep, test_cfg(ridge = 0.01))
  S <- standardize_grm(vanraden_grm(M, 0)[keep, keep])
  expect_equal(mean(diag(fin$grm)), 1.01)
  expect_equal(fin$m_eff, effective_n(S))          # measured before the ridge
  expect_null(finalize_grm(M, "L1", test_cfg()))
})

test_that("qc_markers drops minority-annotation markers before accessions", {
  M <- matrix(NA_real_, 14, 10, dimnames = list(paste0("a", 1:14), paste0("m", 1:10)))
  withr::with_seed(7, {
    M[1:10, 1:5]   <- sample(0:2, 50, replace = TRUE)
    M[11:14, 6:10] <- sample(0:2, 20, replace = TRUE)
  })
  Q <- qc_markers(M, test_cfg(min_maf = 0))
  expect_true(all(colnames(Q) %in% paste0("m", 1:5)))
  expect_false(any(paste0("a", 11:14) %in% rownames(Q)))
  expect_false(anyNA(Q))
})

test_that("impute_glmnet is robust to degenerate columns and deterministic", {
  skip_if_not_installed("glmnet")
  M <- make_dosage(40, 30, seed = 3)
  M[5, 1] <- NA
  M[, 2] <- 2; M[1, 2] <- 0; M[7, 2] <- NA
  M[, 3] <- 1; M[2, 3] <- NA
  out1 <- suppressMessages(impute_glmnet(M))
  out2 <- suppressMessages(impute_glmnet(M))
  expect_false(anyNA(out1))
  expect_identical(out1, out2)
  expect_equal(out1[2, 3], 1)
})

test_that("impute_glmnet does not disturb the caller's random stream", {
  skip_if_not_installed("glmnet")
  M <- make_dosage(30, 20); M[3, 4] <- NA
  set.seed(99); a <- stats::runif(1)
  set.seed(99); invisible(suppressMessages(impute_glmnet(M))); b <- stats::runif(1)
  expect_identical(a, b)
})

# --- the EM combiner -------------------------------------------------------

test_that("eps = 0 reproduces T3BrapiHelpers::covariance_combiner bit for bit", {
  skip_if_not_installed("T3BrapiHelpers")
  skip_if_not("covariance_combiner" %in% getNamespaceExports("T3BrapiHelpers"))
  parts <- random_partials()
  nm <- unique(unlist(lapply(parts, colnames)))
  vi <- lapply(parts, function(g) match(colnames(g), nm))
  df <- c(55, 70, 60)
  ref <- suppressWarnings(T3BrapiHelpers::covariance_combiner(parts, vi, df))
  new <- covariance_combiner(parts, vi, df, eps = 0, loglik_eps = 0)
  expect_identical(new$psi, ref$psi)
  expect_identical(new$loglik_path, ref$loglik_path)
})

test_that("the defaults reproduce BrAPI_pipeline_for_selection's copy bit for bit", {
  oracle <- new.env()
  sys.source(testthat::test_path("fixtures", "pipeline_em_covariance_combiner.R"), oracle)
  parts <- random_partials()
  nm <- unique(unlist(lapply(parts, colnames)))
  vi <- lapply(parts, function(g) match(colnames(g), nm))
  df <- c(55, 70, 60)
  invisible(utils::capture.output(
    ref <- suppressMessages(oracle$EMCovarianceCombiner(parts, vi, degrees_freedom = df))))
  new <- covariance_combiner(parts, vi, df)
  expect_identical(new$psi, ref$psi)
  expect_identical(new$loglik_path, ref$loglik_path)

  # ... and combine_covariances() is exactly the pipeline's .em_combine().
  G <- ref$psi[-1, -1]; G <- (G + t(G)) / 2
  rownames(G) <- colnames(G) <- nm
  expect_identical(combine_covariances(parts, df), G)
})

test_that("the two historical variants differ only through the E-step ridge", {
  parts <- random_partials()
  nm <- unique(unlist(lapply(parts, colnames)))
  vi <- lapply(parts, function(g) match(colnames(g), nm))
  a <- covariance_combiner(parts, vi, eps = 0, loglik_eps = 0)$psi
  b <- covariance_combiner(parts, vi, eps = 0, loglik_eps = 1e-6)$psi
  c <- covariance_combiner(parts, vi, eps = 1e-5, loglik_eps = 0)$psi
  expect_identical(a, b)                       # loglik_eps never touches the estimate
  expect_gt(max(abs(a - c)), 0)                # eps does
})

test_that("combine_covariances returns the named union, with no phantom", {
  parts <- random_partials()
  G <- combine_covariances(parts)
  nm <- unique(unlist(lapply(parts, colnames)))
  expect_equal(dim(G), c(length(nm), length(nm)))
  expect_identical(rownames(G), nm)
  expect_true(isSymmetric(G))
  expect_true(all(is.finite(G)))
  expect_identical(combine_covariances(parts[1]), parts[[1]])
  unnamed <- parts; dimnames(unnamed[[2]]) <- NULL
  expect_error(combine_covariances(unnamed), "names")
})

test_that("covariance_combiner validates its inputs and the likelihood rises", {
  expect_error(covariance_combiner(list(), list()), "Empty")
  expect_error(covariance_combiner(list(diag(2)), list(0:1, 0:1)), "Mismatch")
  expect_error(covariance_combiner(list(diag(2)), list(0:1), degrees_freedom = 1:2),
               "degrees_freedom")
  parts <- random_partials()
  nm <- unique(unlist(lapply(parts, colnames)))
  lp <- covariance_combiner(parts, lapply(parts, function(g) match(colnames(g), nm)),
                            c(8, 8, 8))$loglik_path
  expect_gte(lp[length(lp)], lp[1] - 1e-6)
})

test_that("an unregularized combine fails on a singular partial; the default does not", {
  # Rank-deficient partials: the failure the optimizer's audit hit ("system is
  # computationally singular"), and the reason the E-step is regularized.
  a <- matrix(0, 2, 2, dimnames = rep(list(c("a1", "a2")), 2))
  b <- matrix(0, 2, 2, dimnames = rep(list(c("a2", "a3")), 2))
  expect_error(combine_covariances(list(a, b), control = covcomb_control(eps = 0)),
               "singular")
  expect_no_error(G <- combine_covariances(list(a, b)))
  expect_true(all(is.finite(G)))
})

test_that("the sampling covariance is available and refuses huge problems", {
  cov1 <- matrix(c(1.0, 0.5, 0.5, 2.0), 2)
  cov2 <- matrix(c(1.5, 0.3, 0.3, 1.8), 2)
  res <- covariance_combiner(list(cov1, cov2), list(c(0, 1), c(1, 2)),
                             calc_sampling_cov = TRUE)
  expect_equal(dim(res$sampling_cov), c(6, 6))
  big <- diag(61)
  expect_warning(r <- covariance_combiner(list(big), list(0:60), max_iter = 1,
                                          calc_sampling_cov = TRUE), "O\\(n\\^4\\)")
  expect_null(r$sampling_cov)
})

test_that("the combiner agrees with CovCombR on consistent partials", {
  skip_if_not_installed("CovCombR")
  set.seed(1)
  k <- 6; nm <- paste0("v", 1:k)
  S <- crossprod(matrix(stats::rnorm(k * k), k)) + diag(k)
  dimnames(S) <- list(nm, nm); S <- S / mean(diag(S))
  A <- S[1:4, 1:4]; B <- S[3:6, 3:6]
  ours <- combine_covariances(list(A, B), c(1000, 1000),
                              covcomb_control(max_iter = 500, tol = 1e-8))
  ref <- CovCombR::CovComb(list(A, B), nu = 1000, w = 1, lambda = 1, maxiter = 500)
  std <- function(G) (G / mean(diag(G)))[nm, nm]
  expect_lt(max(abs(std(ours) - std(ref))), 0.02)
  expect_lt(max(abs(std(ours)[1:2, 5:6])), 0.2)
})
