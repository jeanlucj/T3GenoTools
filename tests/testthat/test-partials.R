# The two tiers. What matters: the expensive work is genuinely skipped, and
# skipping it changes nothing about the answer.
#
# NB "delete the VCFs and see if it still works" is not a valid check: bridge
# detection reads the VCF headers regardless. What the cache must avoid is
# re-PARSING them, so that is what is counted.

test_that("build_grm returns the find_and_get_genotypes() shape", {
  local_cache()
  g <- build_grm(fake_conn(), fake_accessions(), cfg = test_cfg())
  expect_named(g, c("protocols", "projects", "protocol_ids", "G", "markers"))
  expect_setequal(g$protocol_ids, c("501", "502"))
  expect_setequal(rownames(g$G), paste0("N", 1:10))    # targets only: bridges dropped
  expect_true(isSymmetric(g$G))
  expect_null(g$markers)                               # two protocols -> no markers
})

test_that("re-deriving G reuses the partials: nothing re-parsed, G identical", {
  local_cache()
  parses <- count_parses()
  cfg <- test_cfg()
  g1 <- build_grm(fake_conn(), fake_accessions(), cfg = cfg)
  first <- parses()
  expect_gt(first, 0)
  unlink(geno_cache_dir(cfg, "grm"), recursive = TRUE)  # bust only the combine
  g2 <- build_grm(fake_conn(), fake_accessions(), cfg = cfg)
  expect_equal(parses(), first)
  expect_identical(g2$G, g1$G)
})

test_that("changing only the EM weights reruns the combine, not the partials", {
  local_cache()
  cfg <- test_cfg()
  g1 <- build_grm(fake_conn(), fake_accessions(), cfg = cfg)
  parts_before <- file.mtime(list.files(geno_cache_dir(cfg, "partials"), full.names = TRUE))
  parses <- count_parses()
  g2 <- build_grm(fake_conn(), fake_accessions(), cfg = test_cfg(grm_df_mean = 120,
                                                                  grm_df_stdev = 40))
  expect_equal(parses(), 0L)
  expect_equal(file.mtime(list.files(geno_cache_dir(cfg, "partials"), full.names = TRUE)),
               parts_before)
  expect_length(list.files(geno_cache_dir(cfg, "grm"), pattern = "^grm_[0-9a-f]+\\.rds$"), 2)
})

test_that("a changed target set reuses the combine", {
  # Training accessions are always kept (force_names), so the set that varies is
  # the prediction targets. The combine ran over targets + bridges; a different
  # subset of it must not rerun it.
  local_cache()
  cfg <- test_cfg()
  parts <- build_partials(fake_conn(), fake_accessions(), cfg = cfg)
  combine_partials(parts, cfg)
  grm_files <- list.files(geno_cache_dir(cfg, "grm"), full.names = TRUE)
  parts$target_names <- c("N1", "N2", "B1")
  parts$force_names  <- c("N1", "N2")
  cm <- combine_partials(parts, cfg)
  expect_equal(rownames(cm$G), c("N1", "N2", "B1"))
  expect_equal(list.files(geno_cache_dir(cfg, "grm"), full.names = TRUE), grm_files)
})

test_that("refresh = TRUE rebuilds every tier", {
  local_cache()
  cfg <- test_cfg()
  build_grm(fake_conn(), fake_accessions(), cfg = cfg)
  parses <- count_parses()
  build_grm(fake_conn(), fake_accessions(), cfg = cfg, refresh = TRUE)
  expect_gt(parses(), 0L)
})

test_that("a rebuilt partial is identical to the cached one (per-protocol seeding)", {
  # The pipeline drew filler panels from one seeded stream, so a protocol served
  # from cache shifted every later protocol's draw.
  local_cache()
  cfg <- test_cfg(panel_min = 8)                      # forces a filler draw
  p1 <- build_partials(fake_conn(), fake_accessions(4), cfg = cfg)
  # Rebuild only the SECOND protocol's partial.
  pdir <- geno_cache_dir(cfg, "partials")
  unlink(list.files(pdir, pattern = "^proto502_", full.names = TRUE))
  p2 <- build_partials(fake_conn(), fake_accessions(4), cfg = cfg)
  expect_identical(p2$proto_grms, p1$proto_grms)
})

test_that("the partial key ignores accessions the protocol does not carry", {
  cfg <- test_cfg()
  k1 <- protocol_key("501", character(0), c("N1", "N2"), c("N1", "N2", "N3"), 0, cfg)
  k2 <- protocol_key("501", character(0), c("N1", "N2", "GHOST"), c("N1", "N2", "N3"), 0, cfg)
  expect_identical(k1, k2)
  k3 <- protocol_key("501", character(0), c("N1", "N2", "N3"), c("N1", "N2", "N3"), 0, cfg)
  expect_false(identical(k1, k3))
  k4 <- protocol_key("501", character(0), c("N1", "N2"), c("N1", "N2", "N3"), 0,
                     test_cfg("T3/Other"))
  expect_false(identical(k1, k4))                     # the database is in the key
})

test_that("changing a tuning setting says why it rebuilds", {
  local_cache()
  build_grm(fake_conn(), fake_accessions(), cfg = test_cfg())
  msgs <- testthat::capture_messages(
    build_grm(fake_conn(), fake_accessions(), cfg = test_cfg(min_maf = 0.2)))
  expect_true(any(grepl("min_maf: 0.01 -> 0.2", msgs)))
})

test_that("the single-protocol case returns markers, from cache too", {
  local_cache()
  cfg <- test_cfg()
  acc <- fake_accessions(7)
  g1 <- build_grm(fake_conn(), acc, cfg = cfg, protocol_id = "501")
  expect_false(is.null(g1$markers))
  expect_setequal(rownames(g1$markers), rownames(g1$G))
  parses <- count_parses()
  g2 <- build_grm(fake_conn(), acc, cfg = cfg, protocol_id = "501")
  expect_equal(parses(), 0L)
  expect_identical(g2$markers, g1$markers)
})

test_that("an ungenotyped training accession is injected as a prior-only line", {
  local_cache()
  acc <- dplyr::bind_rows(fake_accessions(),
                          tibble::tibble(germplasmDbId = "99", germplasmName = "NOGENO"))
  expect_message(g <- build_grm(fake_conn(), acc, cfg = test_cfg()), "Injected 1")
  expect_true("NOGENO" %in% rownames(g$G))
  expect_equal(unname(g$G["NOGENO", setdiff(rownames(g$G), "NOGENO")]),
               rep(0, nrow(g$G) - 1))
  expect_equal(g$G["NOGENO", "NOGENO"], mean(diag(g$G[1:10, 1:10])))
  expect_null(g$markers)
})

test_that("partials cannot be combined under another database's config", {
  local_cache()
  parts <- build_partials(fake_conn(), fake_accessions(), cfg = test_cfg())
  expect_error(combine_partials(parts, test_cfg("T3/Other")), "built for")
})

test_that("bridges are kept for the combine but dropped from G", {
  local_cache()
  parts <- build_partials(fake_conn(), fake_accessions(), cfg = test_cfg())
  expect_true(all(c("B1", "B2") %in% rownames(parts$proto_grms[["501"]])))
  expect_false(any(c("B1", "B2") %in% rownames(combine_partials(parts, test_cfg())$G)))
})

test_that("pedigree partials join the combine and are cached", {
  local_cache()
  parent <- withr::local_tempdir()
  pdir <- file.path(parent, "T3_Test"); dir.create(pdir)
  readr::write_csv(tibble::tibble(germplasmDbId_i = c("1", "2", "1", "3"),
                                  germplasmDbId_j = c("1", "2", "2", "3"),
                                  relationship    = c(1, 1, 0.5, 1)),
                   file.path(pdir, "T3_Test_group1.csv"))
  saveRDS(lapply(1:3, function(i) list(germplasmDbId = i, germplasmName = paste0("N", i))),
          file.path(parent, "germplasm_cache_T3_Test.rds"))
  cfg <- test_cfg()
  parts <- suppressMessages(build_partials(fake_conn(), fake_accessions(), cfg = cfg,
                                           pedigree_dir = pdir))
  expect_length(parts$ped_partials, 1)
  expect_equal(length(partial_dfs(parts, cfg)), 3)
  expect_equal(tail(partial_dfs(parts, cfg), 1), 30)
  expect_length(list.files(geno_cache_dir(cfg, "partials"), pattern = "^pedigree_.*\\.key"), 1)
  g <- combine_partials(parts, cfg)
  expect_null(g$markers)
})
