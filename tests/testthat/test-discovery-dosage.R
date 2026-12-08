test_that("coverage_table parses a ranking, in the server's order", {
  content <- list(results = list(
    counts = list(ranked_genotyping_protocols = list("8", "61"),
                  accessions_by_genotyping_protocol = list(`8` = 30, `61` = 25),
                  accessions_total = 40),
    lookups = list(genotyping_protocols = list(`8` = "GBS POGI", `61` = "Diversity"))))
  ct <- coverage_table(content, "protocol")
  expect_equal(ct$dbId, c("8", "61"))
  expect_equal(ct$name, c("GBS POGI", "Diversity"))
  expect_equal(ct$n_covered, c(30L, 25L))
  expect_equal(ct$n_total, c(40L, 40L))
  expect_equal(nrow(coverage_table(list(results = list()), "project")), 0)
})

test_that("find_geno_sources caches the ranking, but never a failure", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  a <- find_geno_sources(conn, c("2", "1"), cfg, "protocol")
  b <- find_geno_sources(conn, c("1", "2", "2"), cfg, "protocol")   # same request
  expect_equal(a, b)
  expect_equal(conn$calls$coverage, 1L)
  find_geno_sources(conn, c("1", "2"), cfg, "protocol", refresh = TRUE)
  expect_equal(conn$calls$coverage, 2L)

  broken <- conn; broken$filter_geno_protocols <- function(...) stop("boom")
  expect_equal(nrow(find_geno_sources(broken, "99", cfg, "protocol")), 0)
  expect_length(list.files(geno_cache_dir(cfg, "coverage"), pattern = "\\.rds$"), 2)
})

test_that("the same protocol id on two databases never collides", {
  # The bug the whole cache layout exists to prevent.
  local_cache()
  oat <- test_cfg("T3/Oat"); barley <- test_cfg("T3/Barley")
  d_oat    <- make_dosage(5, 10, seed = 1, prefix = "Oat")
  d_barley <- make_dosage(5, 10, seed = 2, prefix = "Bar")
  conn_oat    <- fake_conn(list(`101` = d_oat, `102` = d_oat))
  conn_barley <- fake_conn(list(`101` = d_barley, `102` = d_barley))
  f_oat    <- download_protocol_vcfs(conn_oat, "501", oat)
  f_barley <- download_protocol_vcfs(conn_barley, "501", barley)
  expect_equal(basename(f_oat), basename(f_barley))       # same protocol, same name ...
  expect_false(identical(f_oat, f_barley))                # ... different files
  expect_setequal(read_vcf_samples(f_oat), rownames(d_oat))
  expect_setequal(read_vcf_samples(f_barley), rownames(d_barley))
  expect_equal(conn_barley$calls$download, 1L)            # not served oat's file
  expect_true(all(grepl("T3_Oat", f_oat)) && all(grepl("T3_Barley", f_barley)))
})

test_that("a downloaded VCF is reused, and a failed download is not kept", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  p1 <- download_protocol_vcfs(conn, "501", cfg)
  p2 <- download_protocol_vcfs(conn, "501", cfg)
  expect_equal(p1, p2)
  expect_equal(conn$calls$download, 1L)

  bad <- fake_conn(fail_download = TRUE)
  cfg2 <- test_cfg("T3/Other", download_tries = 2)
  expect_warning(p <- download_protocol_vcfs(bad, "501", cfg2), "Skipping project")
  expect_length(p, 0)
  expect_equal(bad$calls$download, 2L)                     # retried
  # The HTML error page BrAPI.R writes on an HTTP error must not become a "VCF".
  expect_length(list.files(geno_cache_dir(cfg2, "vcf")), 0)
})

test_that("downloads always name the protocol, project and file", {
  local_cache()
  seen <- NULL
  conn <- fake_conn()
  inner <- conn$vcf_archived
  conn$vcf_archived <- function(output, genotyping_protocol_id = NULL,
                                genotyping_project_id = NULL, file_name = NULL) {
    seen <<- list(genotyping_protocol_id, genotyping_project_id, file_name)
    inner(output, genotyping_protocol_id, genotyping_project_id, file_name)
  }
  download_protocol_vcfs(conn, "502", test_cfg())
  expect_false(any(vapply(seen, is.null, logical(1))))
})

test_that("build_alias_lookup degrades to exact matching without a germplasm query", {
  local_cache()
  expect_length(build_alias_lookup(fake_conn(), c("a", "b"), test_cfg()), 0)
  expect_length(build_alias_lookup(list(search = function(...) 1), "a",
                                   test_cfg(use_synonyms = FALSE)), 0)
})

test_that("build_alias_lookup reads the shared whole-database germplasm tier", {
  root <- local_cache()
  cfg <- test_cfg()
  conn <- fake_germ_conn()
  lk <- build_alias_lookup(conn, c("N5", "N6"), cfg)
  expect_equal(unname(lk[c("N5", "N6", "PRELIM_N5")]), c("N5", "N6", "N5"))
  # Restricted to what was asked for: another accession's synonym is not in it.
  expect_false("PRELIM_X" %in% names(lk))

  # One pull serves the next caller, and the next repository: it is the shared
  # germplasm/ tier, not a per-request synonym map.
  n <- conn$calls$germplasm
  expect_equal(n, 1L)
  build_alias_lookup(conn, c("N5", "N6", "SOMEONE_ELSE"), cfg)
  expect_equal(conn$calls$germplasm, n)
  expect_length(list.files(file.path(root, "v1", "T3_Test", "germplasm"),
                           pattern = "^germplasm_[0-9a-f]+\\.rds$"), 1)
  # And no synonyms/ tier is written any more.
  expect_false(dir.exists(file.path(root, "v1", "T3_Test", "synonyms")))
})

test_that("a germplasm pull that fails leaves genotyping running", {
  local_cache()
  # No germplasm table and no way to get one: it falls back to asking for these
  # accessions' synonyms, which fails too, and degrades to identity -- i.e. to
  # exact-name matching. A synonym hiccup must not abort genotyping.
  conn <- fake_conn()
  conn$get <- function(...) stop("HTTP 401")
  conn$search <- function(...) stop("HTTP 401")
  expect_warning(lk <- build_alias_lookup(conn, "N5", test_cfg()),
                 "persistently failed")
  expect_equal(unname(lk["N5"]), "N5")

  # With no $search to fall back to there is nothing to warn about: empty.
  conn2 <- fake_conn()
  conn2$get <- function(...) stop("HTTP 401")
  expect_length(build_alias_lookup(conn2, "N5", test_cfg()), 0)
})

# --- whole-project dosage cache ------------------------------------------

test_that("get_dosage parses once, then serves from the cache", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  d1 <- get_dosage(conn, "101", cfg)
  expect_equal(dim(d1), c(9, 40))
  expect_equal(conn$calls$download, 1L)
  f <- list.files(geno_cache_dir(cfg, "dosage"))
  expect_match(f, "^dosage_101_cp_sz[0-9]+\\.rds$")
  d2 <- get_dosage(conn, "101", cfg)
  expect_identical(d1, d2)
  expect_equal(conn$calls$download, 1L)
  # The raw VCF it downloaded for itself is gone; the stat records its size.
  expect_length(list.files(geno_cache_dir(cfg, "vcf")), 0)
  st <- readRDS(file.path(geno_cache_dir(cfg, "stat"), "stat_101.rds"))
  expect_equal(st$source_size, as.numeric(sub(".*_sz([0-9]+).*", "\\1", f)))
})

test_that("get_dosage serves a coarser thin and a sample subset from one cache", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  full <- get_dosage(conn, "101", cfg)
  thin <- get_dosage(conn, "101", cfg, thin = 4)
  expect_equal(thin, full[, seq(1, 40, by = 4)])
  sub <- get_dosage(conn, "101", cfg, keep_samples = c("N2", "N3", "ghost"))
  expect_setequal(rownames(sub), c("N2", "N3"))
  expect_null(get_dosage(conn, "101", cfg, keep_samples = "ghost"))
  expect_equal(conn$calls$download, 1L)
  alias <- get_dosage(conn, "101", cfg, keep_samples = "FINAL_2",
                      alias_lookup = c(N2 = "FINAL_2"))
  expect_equal(rownames(alias), "FINAL_2")
})

test_that("a budget too small for the project caches it thinned", {
  local_cache()
  cfg <- test_cfg(dosage_budget_bytes = 9 * 10 * 4)     # room for ~10 of 40 markers
  d <- get_dosage(fake_conn(), "101", cfg)
  expect_equal(ncol(d), 10)
  expect_match(list.files(geno_cache_dir(cfg, "dosage")), "_thin4_")
})

test_that("a cache thinned on a smaller machine is re-densified", {
  local_cache()
  small <- test_cfg(dosage_budget_bytes = 9 * 10 * 4)
  conn <- fake_conn()
  get_dosage(conn, "101", small)
  big <- test_cfg()
  expect_message(d <- get_dosage(conn, "101", big), "re-downloading")
  expect_equal(ncol(d), 40)
  expect_equal(conn$calls$download, 2L)
  expect_length(list.files(geno_cache_dir(big, "dosage")), 1)   # the coarse one is gone
})

test_that("a dosage parsed from a different download is stale, not a tie", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  get_dosage(conn, "101", cfg)
  dir <- geno_cache_dir(cfg, "dosage")
  f <- list.files(dir, full.names = TRUE)
  file.copy(f, sub("_sz[0-9]+", "_sz1", f))              # a leftover from another size
  expect_length(list.files(dir), 2)
  expect_equal(conn$calls$download, 1L)
  st <- file.path(geno_cache_dir(cfg, "stat"), "stat_101.rds")
  s <- readRDS(st); s$source_size <- 1; saveRDS(s, st)    # the server's file changed
  cd <- T3GenoTools:::.find_densest_dosage(cfg, "101", "chrom_pos")
  expect_match(basename(cd$path), "_sz1\\.rds$")
})

test_that("marker naming schemes never share a dosage cache entry", {
  local_cache()
  conn <- fake_conn()
  get_dosage(conn, "101", test_cfg(marker_key = "id"))
  expect_equal(conn$calls$download, 1L)
  get_dosage(conn, "101", test_cfg(marker_key = "chrom_pos"))
  expect_equal(conn$calls$download, 2L)
  expect_setequal(sub("_sz.*", "", list.files(geno_cache_dir(test_cfg(), "dosage"))),
                  c("dosage_101_id", "dosage_101_cp"))
})

test_that("an unparseable archive is remembered and not retried", {
  local_cache()
  cfg <- test_cfg(retry_failed_after_days = 0)   # let the "fixed server" retry at once
  conn <- fake_conn()
  # An error page is not a complete file: transient, so retried later and never
  # remembered as unparseable.
  conn$vcf_archived <- function(output, ...) {
    conn$calls$download <- conn$calls$download + 1L
    writeLines("<html>502 Bad Gateway</html>", output)
  }
  expect_error(suppressWarnings(get_dosage(conn, "101", cfg)), "could not download")
  expect_false(file.exists(file.path(geno_cache_dir(cfg, "unparseable"),
                                     "unparseable_101.rds")))
  # A complete archive that is not a standard VCF -- T3's transposed exports put
  # markers in the columns, so the #CHROM row is a list of chromosomes and the
  # next row starts with POS: structural, so remembered.
  conn$vcf_archived <- function(output, ...) {
    conn$calls$download <- conn$calls$download + 1L
    writeLines(c(paste(c("#CHROM", rep(c("1A", "1B"), 6)), collapse = "\t"),
                 paste(c("POS", 1:12), collapse = "\t")), output)
  }
  expect_null(get_dosage(conn, "101", cfg))
  expect_true(file.exists(file.path(geno_cache_dir(cfg, "unparseable"),
                                    "unparseable_101.rds")))
  n <- conn$calls$download
  expect_null(get_dosage(conn, "101", cfg))
  expect_equal(conn$calls$download, n)
})

test_that("a project with several archived files must be named, never prompted", {
  local_cache()
  conn <- fake_conn()
  conn$vcf_archived_list <- function(genotyping_protocol_id = NULL,
                                     genotyping_project_id = NULL) {
    data.frame(protocol_id = c("501", "509"), project_id = "101",
               file_name = c("a.vcf", "b.vcf"), stringsAsFactors = FALSE)
  }
  expect_error(get_dosage(conn, "101", test_cfg()), "name one with `file_name`")
  expect_no_error(get_dosage(conn, "101", test_cfg(), file_name = "a.vcf"))
})

test_that("get_dosage reuses a VCF the protocol tier downloaded, and keeps it", {
  local_cache()
  cfg <- test_cfg()
  conn <- fake_conn()
  vcf <- download_protocol_vcfs(conn, "501", cfg)
  get_dosage(conn, "101", cfg)
  expect_equal(conn$calls$download, 1L)
  expect_true(file.exists(vcf))
})

test_that("a failed download is not retried for a while, unless refreshed", {
  local_cache()
  cfg <- test_cfg(download_tries = 1)
  bad <- fake_conn(fail_download = TRUE)
  expect_warning(download_protocol_vcfs(bad, "501", cfg), "Not retried for 7 day")
  expect_equal(bad$calls$download, 1L)
  expect_message(p <- download_protocol_vcfs(bad, "501", cfg), "failed within the last 7")
  expect_length(p, 0)
  expect_equal(bad$calls$download, 1L)                       # not attempted again
  expect_warning(download_protocol_vcfs(bad, "501", cfg, refresh = TRUE))
  expect_equal(bad$calls$download, 2L)                       # refresh retries
  # The memory expires ...
  f <- list.files(file.path(geno_cache_dir(cfg), "failed"), full.names = TRUE)
  Sys.setFileTime(f, Sys.time() - 8 * 86400)
  expect_warning(download_protocol_vcfs(bad, "501", cfg))
  expect_equal(bad$calls$download, 3L)
  # ... and a success clears it.
  good <- fake_conn()
  expect_length(download_protocol_vcfs(good, "501", cfg, refresh = TRUE), 1)
  expect_length(list.files(file.path(geno_cache_dir(cfg), "failed")), 0)
})
