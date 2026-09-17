# The shared, species-aware cache.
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
#     synonyms/    synonyms_<hash>.rds    + .key.rds
#     failed/      failed_<vcf name>.rds              remembered download failures, expire
#     locks/       <key>.lock/{owner,heartbeat}
#
# Three key styles, each for a stated reason:
#   * VCFs are named by what the server calls them; nothing about them is tunable.
#   * Dosage keeps the optimizer's filename-encoded (project, marker key, thin,
#     size) scheme, because marker DENSITY is negotiable: a cache at thin e serves
#     any coarser request by column subsetting, and a glob for the densest match is
#     the only scheme that expresses "denser than asked for is a hit".
#   * Everything else is request-keyed: the file name carries a hash of the
#     request and a sidecar .key.rds carries the request itself. Hash-named rather
#     than fixed-named because the cache is SHARED -- two projects asking the same
#     protocol for different accessions must not overwrite each other's partial.
#     The sidecar keeps what the fixed-name scheme was good at: when a request
#     misses, the nearest previous request is diffed against it, so a rebuild still
#     says which setting changed.

.CACHE_SCHEMA <- "v1"

#' Where the shared cache lives
#'
#' Resolved in this order, first match wins:
#' 1. the `root` argument;
#' 2. `getOption("T3GenoTools.cache_root")`;
#' 3. the environment variable `T3GENOTOOLS_CACHE`;
#' 4. `tools::R_user_dir("T3GenoTools", "data")`.
#'
#' The default is the *data* directory, not the *cache* directory, on purpose:
#' macOS treats `~/Library/Caches` as purgeable, and these files take hours to
#' rebuild. Note that it is outside any git repository, and so outside any backup
#' that only covers repositories.
#'
#' Point it somewhere else for a cluster run, e.g. node-local scratch.
#'
#' @param root Optional explicit root.
#' @return A path. It is not created.
#' @export
geno_cache_root <- function(root = NULL) {
  pick <- function(x) !is.null(x) && length(x) == 1 && !is.na(x) && nzchar(x)
  if (pick(root)) return(path.expand(root))
  opt <- getOption("T3GenoTools.cache_root")
  if (pick(opt)) return(path.expand(opt))
  env <- Sys.getenv("T3GENOTOOLS_CACHE")
  if (pick(env)) return(path.expand(env))
  tools::R_user_dir("T3GenoTools", which = "data")
}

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
  p <- file.path(geno_cache_root(cfg$cache_root), .CACHE_SCHEMA, cfg$db_slug)
  if (!is.null(tier)) p <- file.path(p, tier)
  if (create) dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}

#' Build a request key
#'
#' Pass only what actually shaped the result: a parameter the step ignores
#' causes rebuilds that change nothing. Character vectors are sorted and
#' de-duplicated, so a reordered accession list is not a different request;
#' numbers are stored as doubles, so `1000L` and `1000` are the same request.
#'
#' @param ... Named components.
#' @return A named list.
#' @export
cache_key <- function(...) {
  key <- list(...)
  if (is.null(names(key)) || any(!nzchar(names(key)))) {
    stop("cache_key() components must all be named.", call. = FALSE)
  }
  lapply(key, function(v) {
    if (is.null(v)) return(NULL)
    if (is.character(v) || is.factor(v)) return(sort(unique(as.character(v))))
    if (is.numeric(v)) {
      v <- as.numeric(v)
      if (length(v) > 1) v <- sort(unique(v))
      return(v)
    }
    v
  })
}

# --- a hash that survives an R upgrade -------------------------------------
# Cache file names are hashes, so the hash must depend on the DATA and nothing
# else. serialize()-based hashes (rlang::hash, digest) do not qualify: format 3
# writes the version of R into the stream, so every R upgrade renames every entry
# and silently rebuilds the whole cache. (Measured: identical partials hash alike
# under R 4.5.2 and differently under R 4.6.1.) This one walks the object and
# hashes its values, types, names and dims as explicit little-endian bytes.

.emit_chr <- function(con, s) {
  s <- enc2utf8(as.character(s))
  n <- ifelse(is.na(s), -1L, nchar(s, type = "bytes"))
  writeBin(length(s), con, size = 4, endian = "little")
  writeBin(as.integer(n), con, size = 4, endian = "little")
  body <- paste(s[!is.na(s)], collapse = "")
  if (nzchar(body)) writeBin(charToRaw(body), con)
}

.emit <- function(con, x) {
  tag <- function(t) writeBin(charToRaw(t), con)
  if (is.null(x)) return(tag("N"))
  if (is.list(x)) {
    tag("L")
    .emit_chr(con, names(x) %||% character())
    writeBin(length(x), con, size = 4, endian = "little")
    for (el in x) .emit(con, el)
    return(invisible())
  }
  if (is.factor(x)) x <- as.character(x)
  switch(typeof(x),
    character = { tag("C"); .emit_chr(con, x) },
    double    = { tag("D"); writeBin(length(x), con, size = 4, endian = "little")
                  writeBin(as.double(x), con, size = 8, endian = "little") },
    integer   = { tag("I"); writeBin(length(x), con, size = 4, endian = "little")
                  writeBin(as.integer(x), con, size = 4, endian = "little") },
    logical   = { tag("B"); writeBin(length(x), con, size = 4, endian = "little")
                  writeBin(as.integer(x), con, size = 4, endian = "little") },
    stop("cannot hash an object of type ", typeof(x), call. = FALSE))
  d <- dim(x)
  if (!is.null(d)) {
    tag("d"); writeBin(as.integer(d), con, size = 4, endian = "little")
    dn <- dimnames(x)
    if (!is.null(dn)) { tag("n"); .emit(con, lapply(dn, function(v) if (is.null(v)) NULL else unname(v))) }
  } else if (!is.null(names(x))) {
    tag("m"); .emit_chr(con, names(x))
  }
  invisible()
}

.md5_raw <- function(bytes) {
  if ("bytes" %in% names(formals(tools::md5sum))) {           # R >= 4.5.0
    return(unname(tools::md5sum(bytes = bytes)))
  }
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(bytes, f)
  unname(tools::md5sum(f))
}

#' A hash that does not change when R does
#'
#' Hashes the values, types, names and dimensions of an object (atomic
#' vectors, matrices and lists of them) as explicit bytes, instead of hashing
#' its serialization, which embeds the R version. Cache file names are built
#' from it, so the shared cache survives an R upgrade.
#'
#' @param x An atomic vector, matrix, or (nested) list of them.
#' @return A 32-character MD5 hex string.
#' @export
stable_hash <- function(x) {
  con <- rawConnection(raw(0), "wb")
  on.exit(close(con))
  .emit(con, x)
  .md5_raw(rawConnectionValue(con))
}

.key_hash <- function(key) substr(stable_hash(key), 1, 16)

.keyed_path <- function(dir, stem, key) {
  file.path(dir, paste0(stem, "_", .key_hash(key), ".rds"))
}

.key_file <- function(path) paste0(tools::file_path_sans_ext(path), ".key.rds")

# Human-readable differences between two keys, most useful first. Empty = same.
.key_diff <- function(old, new) {
  fields <- union(names(old), names(new))
  diffs <- vapply(fields, function(f) {
    a <- old[[f]]; b <- new[[f]]
    if (isTRUE(all.equal(a, b))) return(NA_character_)
    if (is.null(a)) return(sprintf("%s: unset -> %s", f, .key_show(b)))
    if (is.null(b)) return(sprintf("%s: %s -> unset", f, .key_show(a)))
    if (is.character(a) && is.character(b) && (length(a) > 1 || length(b) > 1)) {
      return(sprintf("%s: %d -> %d values%s%s", f, length(a), length(b),
                     .key_examples("+", setdiff(b, a)),
                     .key_examples("-", setdiff(a, b))))
    }
    sprintf("%s: %s -> %s", f, .key_show(a), .key_show(b))
  }, character(1))
  unname(diffs[!is.na(diffs)])
}

.key_show <- function(v, n = 6) {
  if (is.null(v)) return("unset")
  if (inherits(v, "covcomb_control")) return(format(v))
  if (is.list(v)) return(sprintf("<list of %d>", length(v)))
  if (length(v) == 1) return(as.character(v))
  if (length(v) <= n && (is.numeric(v) || is.logical(v))) {
    return(paste(format(v, trim = TRUE), collapse = " "))
  }
  sprintf("%d values", length(v))
}

.key_examples <- function(sign, v, n = 3) {
  if (!length(v)) return("")
  sprintf(" (%s%s%s)", sign, paste(utils::head(v, n), collapse = paste0(", ", sign)),
          if (length(v) > n) ", ..." else "")
}

# Atomic write: a reader never sees a half-written file, and two writers (two
# workers, or two projects sharing the cache) cannot interleave. The pid keeps
# their temp files apart; the leading dot keeps a temp out of any file glob.
.atomic_save <- function(value, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(dirname(path), sprintf(".tmp%d_%s", Sys.getpid(), basename(path)))
  ok <- tryCatch({ saveRDS(value, tmp); file.rename(tmp, path) },
                 error = function(e) e)
  if (inherits(ok, "error") || !isTRUE(ok)) {
    unlink(tmp)
    if (inherits(ok, "error")) stop(ok)
    stop("could not write cache file ", path, call. = FALSE)
  }
  invisible(path)
}

#' Read or write a request-keyed cache entry
#'
#' `keyed_read()` returns the cached value built for exactly `key`, or `NULL`,
#' meaning "rebuild". On a miss it looks for the most recent entry with the same
#' `stem` and reports, as a `t3geno_rebuild` message, which components of the
#' request differ -- so a rebuild says *why*.
#'
#' An entry whose sidecar key is missing is never served: unknown provenance is
#' not evidence of a match.
#'
#' @param dir Cache directory, from [geno_cache_dir()].
#' @param stem File-name prefix, e.g. `"proto47"`.
#' @param key A [cache_key()].
#' @param cfg A [geno_config()] (for progress reporting).
#' @param refresh Ignore any cached value.
#' @param max_age_days Treat an entry older than this as a miss.
#' @param explain On a miss, report how the request differs from the nearest
#'   previous one.
#' @param value Value to store.
#' @return `keyed_read()`: the value or `NULL`. `keyed_write()`: `value`,
#'   invisibly.
#' @name keyed_cache
NULL

#' @rdname keyed_cache
#' @export
keyed_read <- function(dir, stem, key, cfg, refresh = FALSE, max_age_days = Inf,
                       explain = TRUE) {
  if (refresh) return(NULL)
  path <- .keyed_path(dir, stem, key)
  kf   <- .key_file(path)
  if (file.exists(path) && file.exists(kf)) {
    age <- as.numeric(difftime(Sys.time(), file.info(path)$mtime, units = "days"))
    if (is.finite(max_age_days) && age > max_age_days) {
      .note_rebuild(path, sprintf("older than %g day(s)", max_age_days))
      return(NULL)
    }
    .note_cache(cfg, path)
    return(readRDS(path))
  }
  if (!explain) return(NULL)
  # Miss. Explain it against the closest previous request for the same stem.
  prev <- list.files(dir, pattern = paste0("^", .re_escape(stem), "_[0-9a-f]{16}\\.key\\.rds$"),
                     full.names = TRUE)
  if (length(prev)) {
    newest <- prev[which.max(file.info(prev)$mtime)]
    reasons <- tryCatch(.key_diff(readRDS(newest), key), error = function(e) character(0))
    if (length(reasons)) .note_rebuild(path, reasons)
  }
  NULL
}

#' @rdname keyed_cache
#' @export
keyed_write <- function(dir, stem, key, value) {
  path <- .keyed_path(dir, stem, key)
  # Payload first, then the key: a crash in between leaves a payload with no key,
  # which keyed_read() refuses -- the safe failure.
  .atomic_save(value, path)
  .atomic_save(key, .key_file(path))
  invisible(value)
}

.re_escape <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

#' Identify files by name and size
#'
#' Deliberately **not** by modification time: a copy, an rsync or a restore from
#' backup changes mtime without changing content, and keying on it would rebuild
#' every partial -- hours of work. Size catches a truncated or replaced file;
#' hashing gigabytes to do better is not worth it.
#'
#' @param paths File paths.
#' @return A sorted character vector of `"name|size"`.
#' @export
file_stamp <- function(paths) {
  if (!length(paths)) return(character(0))
  sort(sprintf("%s|%s", basename(paths), file.size(paths)))
}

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
  .atomic_save(list(reason = reason, when = Sys.time(), schema = .CACHE_SCHEMA),
               .neg_path(cfg, id))
}

# --- cross-process locking -------------------------------------------------
# dir.create() is the atomic primitive. The cache is shared by every project on
# the machine, so a lock can be held by a process in a different repository.
#
# A lock is stale when
#   (a) its owner is on THIS host and that pid is no longer alive, or
#   (b) its heartbeat has not been touched for `stale_minutes`.
# (a) catches a crashed holder in seconds. (b) is the only test available for a
# holder on another host, and because a live holder refreshes its heartbeat, a
# slow-but-alive holder is never robbed. The optimizer judged staleness by the
# lock's mtime alone, which cannot tell "dead" from "slow" (its dev thread #7).

.lock_path <- function(cfg, key) {
  file.path(geno_cache_dir(cfg, "locks"), paste0(gsub("[^A-Za-z0-9_.-]", "_", key), ".lock"))
}

.pid_alive <- function(pid) {
  if (is.na(pid)) return(FALSE)
  # Signal 0 delivers nothing; it only asks whether the process exists.
  isTRUE(tools::pskill(pid, signal = 0L))
}

.lock_stale <- function(p, stale_minutes) {
  owner <- tryCatch(readRDS(file.path(p, "owner")), error = function(e) NULL)
  if (!is.null(owner) && identical(owner$host, Sys.info()[["nodename"]]) &&
      !.pid_alive(owner$pid)) {
    return(TRUE)
  }
  hb <- file.path(p, "heartbeat")
  ref <- if (file.exists(hb)) hb else p
  age <- as.numeric(difftime(Sys.time(), file.info(ref)$mtime, units = "mins"))
  is.finite(age) && age > stale_minutes
}

.acquire_lock <- function(cfg, key, stale_minutes = 90) {
  p <- .lock_path(cfg, key)
  dir.create(dirname(p), showWarnings = FALSE, recursive = TRUE)
  if (dir.exists(p) && .lock_stale(p, stale_minutes)) {
    message(sprintf("lock %s: holder is gone -- breaking it", key))
    unlink(p, recursive = TRUE)
  }
  if (!suppressWarnings(dir.create(p, showWarnings = FALSE))) return(FALSE)
  version <- tryCatch(as.character(utils::packageVersion("T3GenoTools")),
                      error = function(e) NA_character_)
  # pid liveness is tested with a signal, which only works for our own processes.
  # That is sufficient: the cache root is per-user, so its locks are too.
  saveRDS(list(host = Sys.info()[["nodename"]], pid = Sys.getpid(),
               time = Sys.time(), package = version),
          file.path(p, "owner"))
  file.create(file.path(p, "heartbeat"))
  TRUE
}

.release_lock <- function(cfg, key) {
  unlink(.lock_path(cfg, key), recursive = TRUE)
  invisible(NULL)
}

# Touch the heartbeat of a lock this process holds. Call it from long loops.
.heartbeat <- function(cfg, key) {
  hb <- file.path(.lock_path(cfg, key), "heartbeat")
  if (file.exists(hb)) Sys.setFileTime(hb, Sys.time())
  invisible(NULL)
}

# Run `expr` holding `key`. `ready()` says whether the work is already done (by
# someone else); if so `on_ready()` is returned without taking the lock. If the
# lock cannot be had within `wait_minutes`, proceed without it: duplicated work is
# wasteful, never wrong -- and it is said out loud.
.with_lock <- function(cfg, key, expr, ready = function() FALSE,
                       on_ready = function() NULL, wait_minutes = 60,
                       stale_minutes = 90, poll_seconds = 15) {
  if (isTRUE(ready())) return(on_ready())
  held <- .acquire_lock(cfg, key, stale_minutes)
  if (!held) {
    message(sprintf("waiting for another process to finish %s (up to %g min)",
                    key, wait_minutes))
    waited <- 0
    while (waited < wait_minutes * 60 && !held) {
      Sys.sleep(poll_seconds); waited <- waited + poll_seconds
      if (isTRUE(ready())) return(on_ready())
      held <- .acquire_lock(cfg, key, stale_minutes)
    }
    if (!held) {
      message(sprintf("%s: gave up waiting -- proceeding without the lock", key))
      return(force(expr))
    }
  }
  on.exit(.release_lock(cfg, key), add = TRUE)
  force(expr)
}
