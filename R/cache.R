# The shared cache, as this package sees it.
#
# The primitives -- root and partition resolution, request keys, the stable hash,
# atomic writes and the cross-process locks -- live in T3Cache, so that every
# project that reads T3 writes into the SAME cache under the same rules. (They
# were here first; a package that only wants a germplasm table should not have to
# depend on a genotype package to get them.) What is left in this file is the
# part that is specific to genotyping: the tier layout, the negative cache, and
# the binding of every call to a geno_config().
#
# Layout (see geno_cache_dir()):
#
#   <root>/v1/<db_slug>/
#     vcf/         proto<pid>_proj<projid>.vcf        downloaded archives; filename is the key
#     dosage/      dosage_<projid>_<mk>[_thin<e>]_sz<bytes>.rds
#                                                     filename-encoded key (density is negotiable)
#     stat/        stat_<projid>.rds                  {n_samples, n_markers, source_size}
#     unparseable/ unparseable_<projid>.rds           permanent negative cache
#     partials/    proto<pid>_<hash>.rds  + .key.rds  request-keyed
#     grm/         grm_<hash>.rds         + .key.rds  request-keyed
#     coverage/    coverage_<hash>.rds    + .key.rds  request-keyed, with a TTL
#     archive/     archive_<pid>.rds                  archived-file list, with a TTL
#     proj_acc/    proj_acc_<projid>.rds              project -> accession names, with a TTL
#     failed/      failed_<vcf name>.rds              remembered download failures, expire
#     locks/       <key>.lock/{owner,heartbeat}
#
#   Other packages write other tiers of the same partition: T3BrapiHelpers owns
#   germplasm/ (whole-database accession metadata). There is no synonyms/ tier
#   any more -- it was a request-keyed subset of germplasm/, and keeping both is
#   how the two disagreed.
#
# Three key styles, each for a stated reason:
#   * VCFs are named by what the server calls them; nothing about them is tunable.
#   * Dosage keeps the optimizer's filename-encoded (project, marker key, thin,
#     size) scheme, because marker DENSITY is negotiable: a cache at thin e serves
#     any coarser request by column subsetting, and a glob for the densest match is
#     the only scheme that expresses "denser than asked for is a hit".
#   * Everything else is request-keyed: see T3Cache's keyed_read().

#' @importFrom T3Cache cache_key
#' @export
T3Cache::cache_key

#' @importFrom T3Cache stable_hash
#' @export
T3Cache::stable_hash

#' @importFrom T3Cache file_stamp
#' @export
T3Cache::file_stamp

#' @importFrom T3Cache keyed_write
#' @export
T3Cache::keyed_write

#' Where the shared cache lives
#'
#' A thin wrapper on [T3Cache::t3_cache_root()], which resolves it in this
#' order, first match wins: the `root` argument;
#' `getOption("T3Cache.cache_root")`; `getOption("T3GenoTools.cache_root")`; the
#' environment variable `T3_CACHE`; the environment variable
#' `T3GENOTOOLS_CACHE` (deprecated -- the cache no longer holds only genotypes --
#' honoured with one warning per session); `tools::R_user_dir("T3GenoTools",
#' "data")`.
#'
#' The default path still says `T3GenoTools`, and the *data* directory rather
#' than the *cache* directory, on purpose: that is where the existing cache is,
#' and macOS treats `~/Library/Caches` as purgeable while these files take hours
#' to rebuild. Note that it is outside any git repository, and so outside any
#' backup that only covers repositories.
#'
#' @param root Optional explicit root.
#' @return A path. It is not created.
#' @export
geno_cache_root <- function(root = NULL) T3Cache::t3_cache_root(root)

#' The cache partition for a database name
#'
#' A thin wrapper on [T3Cache::t3_db_slug()]: `"T3/Oat"` becomes `"T3_Oat"`, and
#' so do `"T3 Oat"` and `"oat.triticeaetoolbox.org"`. One database, one
#' partition, whatever the caller called it -- nothing used to stop two
#' repositories spelling a database differently and getting two partitions of it.
#' [T3Cache::t3_databases()] lists what is known; an unknown name is slugified.
#'
#' @param db_name A database name.
#' @return A single string safe to use as a directory name.
#' @examples
#' db_slug("T3/Barley")
#' @export
db_slug <- function(db_name) T3Cache::t3_db_slug(db_name)

#' A directory inside the shared cache
#'
#' @param cfg A [geno_config()].
#' @param tier Subdirectory, e.g. `"vcf"`, `"dosage"`, `"partials"`, `"grm"`.
#'   `NULL` gives the database partition itself.
#' @param create Create the directory if it does not exist.
#' @return A path.
#' @export
geno_cache_dir <- function(cfg, tier = NULL, create = FALSE) {
  .check_cfg(cfg)
  T3Cache::t3_cache_dir(cfg$db_name, tier = tier, create = create,
                        root = cfg$cache_root)
}

#' Read a request-keyed cache entry
#'
#' [T3Cache::keyed_read()] with this package's narration wired in: a hit is
#' reported through `.note_cache()` (so it is gated by `cfg$progress`) and a
#' rebuild reason through `.note_rebuild()` (so it is not -- it explains why a
#' step that normally takes seconds is about to take an hour). Write with
#' [T3Cache::keyed_write()], which this package re-exports.
#'
#' @param dir Cache directory, from [geno_cache_dir()].
#' @param stem File-name prefix, e.g. `"proto47"`.
#' @param key A [cache_key()].
#' @param cfg A [geno_config()] (for progress reporting).
#' @param refresh Ignore any cached value.
#' @param max_age_days Treat an entry older than this as a miss.
#' @param explain On a miss, report how the request differs from the nearest
#'   previous one.
#' @return The value, or `NULL` meaning "rebuild".
#' @export
keyed_read <- function(dir, stem, key, cfg, refresh = FALSE, max_age_days = Inf,
                       explain = TRUE) {
  T3Cache::keyed_read(dir, stem, key, refresh = refresh,
                      max_age_days = max_age_days, explain = explain,
                      on_hit = function(path) .note_cache(cfg, path),
                      on_rebuild = .note_rebuild)
}

# --- the primitives, under the names the rest of the package uses ------------

.atomic_save <- function(value, path) T3Cache::cache_save(value, path)
.keyed_path  <- function(dir, stem, key) T3Cache::keyed_path(dir, stem, key)
.key_file    <- function(path) paste0(tools::file_path_sans_ext(path), ".key.rds")
.re_escape   <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

# --- simple single-file entries with a TTL ---------------------------------

.ttl_read <- function(path, max_age_days, refresh) {
  if (refresh || !file.exists(path)) return(NULL)
  age <- as.numeric(difftime(Sys.time(), file.info(path)$mtime, units = "days"))
  if (is.finite(max_age_days) && age > max_age_days) return(NULL)
  readRDS(path)
}

# --- negative cache ----------------------------------------------------------
# A failure that is STRUCTURAL (a complete archive that is not a VCF) rather than
# transient must not be retried every run. Delete the file to force a retry.

.neg_path <- function(cfg, id) {
  file.path(geno_cache_dir(cfg, "unparseable"), paste0("unparseable_", id, ".rds"))
}
.neg_hit  <- function(cfg, id) file.exists(.neg_path(cfg, id))
.neg_mark <- function(cfg, id, reason) {
  .atomic_save(list(reason = reason, when = Sys.time(),
                    schema = T3Cache::t3_cache_schema()),
               .neg_path(cfg, id))
}

# --- cross-process locking -------------------------------------------------
# T3Cache's locks, keyed inside this config's partition. The cache is shared by
# every project on the machine, so a lock can be held by a process in a
# different repository -- including one that is not using this package.

.lock_dir    <- function(cfg) geno_cache_dir(cfg, "locks")
.lock_path   <- function(cfg, key) T3Cache::cache_lock_path(.lock_dir(cfg), key)
.lock_stale  <- function(p, stale_minutes) T3Cache::cache_lock_stale(p, stale_minutes)
.acquire_lock <- function(cfg, key, stale_minutes = 90) {
  T3Cache::cache_lock_acquire(.lock_dir(cfg), key, stale_minutes,
                              package = "T3GenoTools")
}
.release_lock <- function(cfg, key) T3Cache::cache_lock_release(.lock_dir(cfg), key)

# Touch the heartbeat of a lock this process holds. Call it from long loops.
.heartbeat <- function(cfg, key) T3Cache::cache_lock_heartbeat(.lock_dir(cfg), key)

.with_lock <- function(cfg, key, expr, ready = function() FALSE,
                       on_ready = function() NULL, wait_minutes = 60,
                       stale_minutes = 90, poll_seconds = 15) {
  T3Cache::with_cache_lock(.lock_dir(cfg), key, expr = expr, ready = ready,
                           on_ready = on_ready, wait_minutes = wait_minutes,
                           stale_minutes = stale_minutes,
                           poll_seconds = poll_seconds,
                           package = "T3GenoTools")
}
