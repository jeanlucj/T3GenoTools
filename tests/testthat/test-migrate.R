# A pipeline-layout data/ directory, built by the pipeline's own rules.
fake_pipeline_data <- function(dir, cfg_pipeline) {
  conn <- fake_conn()
  vdir <- file.path(dir, "vcf_cache"); dir.create(vdir, recursive = TRUE)
  pdir <- file.path(dir, "partials");  dir.create(pdir)
  write_test_vcf(file.path(vdir, "proto501_proj101.vcf"),
                 make_dosage(9, 40, seed = 11, prefix = "N"))
  f <- file.path(vdir, "proto501_proj101.vcf")
  # An old-style key: exactly the fields BrAPI_pipeline_for_selection recorded.
  old_key <- list(protocol = "501", files = file_stamp(f),
                  relevant = c("N1", "N2", "N3"), n_all_samples = 9L,
                  panel_min = 1000, max_missing = 0.5, min_maf = 0.01,
                  impute = "mean", density = 10000, seed = 2345, aliases = 0L)
  saveRDS(list(dosage = matrix(1), grm = diag(2), m_eff = 2), file.path(pdir, "proto501.rds"))
  saveRDS(old_key, file.path(pdir, "proto501.key.rds"))
  saveRDS(diag(3), file.path(dir, "combined_G.rds"))
  invisible(dir)
}

test_that("a dry run changes nothing and lists what it would do", {
  root <- local_cache()
  from <- fake_pipeline_data(withr::local_tempdir(), NULL)
  plan <- suppressMessages(migrate_cache(from, "T3/Oat", "pipeline"))
  expect_setequal(plan$action, c("link", "copy_keyed", "report"))
  expect_true(all(plan$status[plan$action != "report"] == "planned"))
  expect_false(dir.exists(file.path(root, "v1")))
})

test_that("a migrated pipeline partial is a cache HIT for the pipeline's settings", {
  root <- local_cache()
  from <- fake_pipeline_data(withr::local_tempdir(), NULL)
  suppressMessages(migrate_cache(from, "T3/Oat", "pipeline", dry_run = FALSE))
  pipeline_cfg <- geno_config("T3/Oat", impute = "mean", parser = "vcfR",
                              marker_key = "chrom_pos", ridge_order = "ridge_first",
                              progress = FALSE)
  # Rebuild the key the way build_partials() does, from the migrated VCF.
  vcf <- file.path(geno_cache_dir(pipeline_cfg, "vcf"), "proto501_proj101.vcf")
  expect_true(file.exists(vcf))
  key <- protocol_key("501", vcf, c("N1", "N2", "N3", "ZZ"), paste0("N", 1:9), 0,
                      pipeline_cfg)
  hit <- keyed_read(geno_cache_dir(pipeline_cfg, "partials"), "proto501", key, pipeline_cfg)
  expect_equal(hit$m_eff, 2)
  # ... and a MISS for the package defaults, which the pipeline never used.
  default_cfg <- geno_config("T3/Oat", impute = "mean", progress = FALSE)
  expect_null(keyed_read(geno_cache_dir(default_cfg, "partials"), "proto501",
                         protocol_key("501", vcf, c("N1", "N2", "N3"), paste0("N", 1:9),
                                      0, default_cfg),
                         default_cfg, explain = FALSE))
})

test_that("migration hard-links VCFs, copies partials, and leaves the source working", {
  root <- local_cache()
  from <- fake_pipeline_data(withr::local_tempdir(), NULL)
  src_vcf <- file.path(from, "vcf_cache", "proto501_proj101.vcf")
  src_part <- file.path(from, "partials", "proto501.rds")
  suppressMessages(migrate_cache(from, "T3/Oat", "pipeline", dry_run = FALSE))
  dst_vcf <- file.path(root, "v1", "T3_Oat", "vcf", "proto501_proj101.vcf")
  expect_true(file.exists(src_vcf) && file.exists(dst_vcf))
  inode <- function(p) {
    as.character(system2("stat", c(if (Sys.info()[["sysname"]] == "Darwin") "-f %i" else "-c %i",
                                   shQuote(p)), stdout = TRUE))
  }
  expect_identical(inode(src_vcf), inode(dst_vcf))                  # same bytes
  dst_part <- list.files(file.path(root, "v1", "T3_Oat", "partials"),
                         pattern = "^proto501_[0-9a-f]+\\.rds$", full.names = TRUE)
  expect_length(dst_part, 1)
  expect_false(identical(inode(src_part), inode(dst_part)))        # independent
  # The pipeline rewriting its partial in place must not touch the shared copy.
  saveRDS("rewritten", src_part)
  expect_equal(readRDS(dst_part)$m_eff, 2)
  # The reference results are left alone and reported.
  expect_false(file.exists(file.path(root, "v1", "T3_Oat", "combined_G.rds")))
  ledger <- list.files(file.path(root, "v1", "_migration"), pattern = "^ledger_")
  expect_length(ledger, 1)
})

test_that("migrating twice is harmless", {
  local_cache()
  from <- fake_pipeline_data(withr::local_tempdir(), NULL)
  suppressMessages(migrate_cache(from, "T3/Oat", "pipeline", dry_run = FALSE))
  plan <- suppressMessages(migrate_cache(from, "T3/Oat", "pipeline", dry_run = FALSE))
  expect_true(all(plan$status[plan$action != "report"] == "already-present"))
})

test_that("optimizer dosages move into the 'id' scheme with their source size", {
  root <- local_cache()
  from <- withr::local_tempdir()
  dir.create(file.path(from, "dosage")); dir.create(file.path(from, "stat"))
  dir.create(file.path(from, "unparseable")); dir.create(file.path(from, "cache"))
  d <- make_dosage(3, 4)
  saveRDS(d, file.path(from, "dosage", "dosage_777_sz12345.rds"))
  saveRDS(d, file.path(from, "dosage_888_thin3_sz99.rds"))           # legacy flat
  saveRDS(list(n_samples = 3L, n_markers = 4L), file.path(from, "stat", "stat_777.rds"))
  saveRDS(list(reason = "x"), file.path(from, "unparseable", "unparseable_5.rds"))
  plan <- suppressMessages(migrate_cache(from, "T3/Wheat", "optimizer", dry_run = FALSE))
  expect_true(file.path(normalizePath(from), "cache") %in% plan$from[plan$action == "report"])

  cfg <- geno_config("T3/Wheat", marker_key = "id", progress = FALSE)
  ddir <- geno_cache_dir(cfg, "dosage")
  expect_setequal(list.files(ddir), c("dosage_777_id_sz12345.rds",
                                      "dosage_888_id_thin3_sz99.rds"))
  expect_equal(readRDS(file.path(geno_cache_dir(cfg, "stat"), "stat_777.rds"))$source_size,
               12345)
  # Served to an "id" request without any download ...
  never <- list(vcf_archived_list = function(...) stop("no download expected"))
  expect_identical(get_dosage(never, "777", cfg), d)
  # ... and never to a "chrom_pos" request.
  expect_null(T3GenoTools:::.find_densest_dosage(
    geno_config("T3/Wheat", progress = FALSE), "777", "chrom_pos"))
  expect_true(file.exists(file.path(geno_cache_dir(cfg, "unparseable"), "unparseable_5.rds")))
})

test_that("migration needs an existing directory", {
  expect_error(migrate_cache("/no/such/dir", "T3/Oat"), "no such directory")
})
