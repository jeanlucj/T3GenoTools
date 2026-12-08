test_that("geno_config requires a database name and validates its settings", {
  expect_error(geno_config(), "db_name")
  expect_error(geno_config(""), "db_name")
  expect_error(geno_config("T3/Oat", max_missing = 2), "max_missing")
  expect_error(geno_config("T3/Oat", em_control = list()), "covcomb_control")
  cfg <- geno_config("T3/Oat", panel_min = 1000L)
  expect_s3_class(cfg, "geno_config")
  expect_identical(cfg$panel_min, 1000)          # stored as a double
  expect_equal(cfg$db_slug, "T3_Oat")
})

test_that("db_slug follows the BrAPI_pedigree_relmat convention", {
  expect_equal(db_slug("T3/Oat"), "T3_Oat")
  expect_equal(db_slug("T3/Wheat Sandbox"), "T3_Wheat_Sandbox")
  expect_equal(db_slug("/T3//Barley/"), "T3_Barley")
  expect_error(db_slug("///"), "usable")
  # One registry, so one partition however a repository spells a database.
  expect_equal(db_slug("oat.triticeaetoolbox.org"), "T3_Oat")
  expect_equal(db_slug("T3/Oat [SANDBOX]"), "T3_Oat_Sandbox")
})

test_that("a database name is canonicalized before it goes into a key", {
  # db_name is in every cache key: two spellings of one database would share a
  # partition and not share its keys.
  expect_equal(geno_config("oat.triticeaetoolbox.org")$db_name, "T3/Oat")
  expect_equal(geno_config("T3/Oat [SANDBOX]")$db_name, "T3/Oat Sandbox")
  expect_equal(geno_config("T3/Test")$db_name, "T3/Test")   # unknown, unchanged
})

test_that("the cache root resolves argument > option > env var > R_user_dir", {
  withr::local_options(T3Cache.cache_root = NULL, T3GenoTools.cache_root = NULL)
  withr::local_envvar(T3_CACHE = "", T3GENOTOOLS_CACHE = "")
  expect_equal(geno_cache_root(), tools::R_user_dir("T3GenoTools", "data"))
  withr::local_envvar(T3_CACHE = "/env/root")
  expect_equal(geno_cache_root(), "/env/root")
  withr::local_options(T3GenoTools.cache_root = "/opt/root")
  expect_equal(geno_cache_root(), "/opt/root")
  expect_equal(geno_cache_root("/arg/root"), "/arg/root")
})

test_that("T3GENOTOOLS_CACHE still works, with a deprecation warning", {
  withr::local_options(T3Cache.cache_root = NULL, T3GenoTools.cache_root = NULL)
  withr::local_envvar(T3_CACHE = "", T3GENOTOOLS_CACHE = "/legacy/root")
  withr::defer(T3Cache:::.reset_envvar_warning())
  T3Cache:::.reset_envvar_warning()
  expect_warning(expect_equal(geno_cache_root(), "/legacy/root"),
                 class = "t3cache_deprecated_envvar")
})

test_that("the default root is the data dir, not the purgeable cache dir", {
  withr::local_options(T3Cache.cache_root = NULL, T3GenoTools.cache_root = NULL)
  withr::local_envvar(T3_CACHE = "", T3GENOTOOLS_CACHE = "")
  expect_false(identical(geno_cache_root(), tools::R_user_dir("T3GenoTools", "cache")))
})

test_that("cache directories are partitioned by schema and database", {
  root <- local_cache()
  expect_equal(geno_cache_dir(test_cfg("T3/Oat"), "partials"),
               file.path(root, "v1", "T3_Oat", "partials"))
  expect_false(dir.exists(geno_cache_dir(test_cfg("T3/Oat"), "grm")))
  expect_true(dir.exists(geno_cache_dir(test_cfg("T3/Oat"), "grm", create = TRUE)))
})

test_that("cache_key ignores order and integer-vs-double", {
  expect_identical(cache_key(a = c("y", "x", "x"), n = 1000L),
                   cache_key(a = c("x", "y"), n = 1000))
  expect_error(cache_key(1), "named")
})

test_that("keyed_read serves only the exact request, and explains a miss", {
  local_cache()
  cfg <- test_cfg()
  dir <- geno_cache_dir(cfg, "partials")
  k1 <- cache_key(protocol = "47", impute = "mean", relevant = c("a", "b"))
  expect_null(keyed_read(dir, "proto47", k1, cfg))
  keyed_write(dir, "proto47", k1, "value1")
  expect_equal(keyed_read(dir, "proto47", k1, cfg), "value1")
  expect_null(keyed_read(dir, "proto47", k1, cfg, refresh = TRUE))

  k2 <- cache_key(protocol = "47", impute = "glmnet", relevant = c("a", "b", "c"))
  msgs <- testthat::capture_messages(res <- keyed_read(dir, "proto47", k2, cfg))
  expect_null(res)
  expect_match(paste(msgs, collapse = ""), "impute: mean -> glmnet")
  expect_match(paste(msgs, collapse = ""), "relevant: 2 -> 3 values \\(\\+c\\)")
  expect_silent(keyed_read(dir, "proto47", k2, cfg, explain = FALSE))

  # Two requests coexist: a shared cache must not let one overwrite the other.
  keyed_write(dir, "proto47", k2, "value2")
  expect_equal(keyed_read(dir, "proto47", k1, cfg), "value1")
  expect_equal(keyed_read(dir, "proto47", k2, cfg), "value2")
})

test_that("an entry without its key is never served", {
  local_cache()
  cfg <- test_cfg()
  dir <- geno_cache_dir(cfg, "grm")
  k <- cache_key(x = 1)
  keyed_write(dir, "grm", k, 42)
  unlink(list.files(dir, pattern = "\\.key\\.rds$", full.names = TRUE))
  expect_null(keyed_read(dir, "grm", k, cfg))
})

test_that("keyed_read honours max_age_days", {
  local_cache()
  cfg <- test_cfg()
  dir <- geno_cache_dir(cfg, "coverage")
  k <- cache_key(x = 1)
  keyed_write(dir, "coverage", k, 1)
  f <- list.files(dir, pattern = "^coverage_[0-9a-f]+\\.rds$", full.names = TRUE)
  Sys.setFileTime(f, Sys.time() - 10 * 86400)
  expect_message(expect_null(keyed_read(dir, "coverage", k, cfg, max_age_days = 7)),
                 "older than 7")
  expect_equal(keyed_read(dir, "coverage", k, cfg, max_age_days = 30), 1)
})

test_that("rebuild reasons are shown even when progress is off", {
  local_cache()
  cfg <- test_cfg()                           # progress = FALSE
  dir <- geno_cache_dir(cfg, "partials")
  keyed_write(dir, "p", cache_key(a = 1), 1)
  expect_message(keyed_read(dir, "p", cache_key(a = 2), cfg), class = "t3geno_rebuild")
  # ... and ordinary narration is not.
  expect_silent(T3GenoTools:::.note(cfg, "hello"))
})

test_that("progress messages can be re-routed by class", {
  cfg <- test_cfg(); cfg$progress <- TRUE
  seen <- character()
  withCallingHandlers(
    T3GenoTools:::.note(cfg, "narration"),
    t3geno_progress = function(m) {
      seen <<- c(seen, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  expect_equal(seen, "narration\n")
})

test_that("file_stamp ignores mtime but notices a changed size", {
  f <- withr::local_tempfile(fileext = ".vcf")
  writeLines("x", f); s1 <- file_stamp(f)
  Sys.setFileTime(f, Sys.time() + 3600)
  expect_equal(file_stamp(f), s1)
  writeLines(c("x", "y"), f)
  expect_false(identical(file_stamp(f), s1))
})

test_that("a lock held by a dead process on this host is broken at once", {
  local_cache()
  cfg <- test_cfg()
  p <- T3GenoTools:::.lock_path(cfg, "k")
  dir.create(p, recursive = TRUE)
  saveRDS(list(host = Sys.info()[["nodename"]], pid = 999999L), file.path(p, "owner"))
  file.create(file.path(p, "heartbeat"))
  expect_true(T3GenoTools:::.lock_stale(p, stale_minutes = 90))
})

test_that("a live holder with a fresh heartbeat is never robbed", {
  local_cache()
  cfg <- test_cfg()
  expect_true(T3GenoTools:::.acquire_lock(cfg, "k"))       # held by this process
  expect_false(T3GenoTools:::.acquire_lock(cfg, "k"))      # not re-acquirable
  expect_false(T3GenoTools:::.lock_stale(T3GenoTools:::.lock_path(cfg, "k"), 90))
  T3GenoTools:::.release_lock(cfg, "k")
  expect_true(T3GenoTools:::.acquire_lock(cfg, "k"))
})

test_that("a remote holder is judged by its heartbeat alone", {
  local_cache()
  cfg <- test_cfg()
  p <- T3GenoTools:::.lock_path(cfg, "k")
  dir.create(p, recursive = TRUE)
  saveRDS(list(host = "some-other-node", pid = 1L), file.path(p, "owner"))
  hb <- file.path(p, "heartbeat")
  file.create(hb)
  expect_false(T3GenoTools:::.lock_stale(p, 90))            # fresh heartbeat
  Sys.setFileTime(hb, Sys.time() - 120 * 60)
  expect_true(T3GenoTools:::.lock_stale(p, 90))             # silent for 2 h
})

test_that(".with_lock returns someone else's result instead of redoing it", {
  local_cache()
  cfg <- test_cfg()
  out <- T3GenoTools:::.with_lock(cfg, "k", expr = stop("should not run"),
                                  ready = function() TRUE, on_ready = function() "done")
  expect_equal(out, "done")
  expect_equal(T3GenoTools:::.with_lock(cfg, "k", expr = 1 + 1), 2)
  expect_false(dir.exists(T3GenoTools:::.lock_path(cfg, "k")))   # released
})

test_that("stable_hash is pinned: a change here renames every cache entry", {
  # The primitive lives in T3Cache now; this checks that the shared cache's file
  # names did not move when it did. Verified identical under R 4.5.2 and R 4.6.1
  # (rlang::hash was not).
  x <- list(a = c("x", NA, ""), b = c(1.5, NA, -0), c = 1:3,
            d = matrix(1:4 / 3, 2, dimnames = list(c("r1", "r2"), NULL)),
            e = NULL, f = c(TRUE, NA))
  expect_identical(stable_hash(x), "3b1401c24912fb69ebe1a9b129846087")
})

test_that("stable_hash distinguishes what should differ", {
  h <- stable_hash
  expect_false(h(1L) == h(1))                         # type
  expect_false(h(NA_character_) == h("NA"))           # NA is not the string "NA"
  expect_false(h(c("ab", "c")) == h(c("a", "bc")))    # element boundaries
  expect_false(h(list(a = 1)) == h(list(b = 1)))      # names
  expect_false(h(matrix(1:6, 2)) == h(matrix(1:6, 3)))   # dims
  m <- matrix(1, 1, 1, dimnames = list("r", "c"))
  expect_false(h(m) == h(unname(m)))                  # dimnames
  expect_true(h(list(1, "a")) == h(list(1, "a")))
  # A names attribute on a dimnames component is not data.
  m2 <- m; rownames(m2) <- c(alias = "r")
  expect_identical(h(m2), h(m))
  expect_error(h(function() 1), "cannot hash")
})

# The md5 fallback for R < 4.5 is tested where it now lives, in T3Cache.
