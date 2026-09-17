# Whole-project dosage matrices, cached once at the densest thinning the memory
# budget allows (the optimizer's design).
#
# File name:  dosage_<project>_<mk>[_thin<e>]_sz<bytes>.rds
#   <mk>     marker naming: "cp" (chrom_pos) or "id". Part of the name so a cache
#            written under one scheme is never served to a request for the other.
#   thin<e>  every e-th marker was kept (absent = every marker).
#   sz<n>    size in bytes of the VCF it was parsed from.
#
# The key lives in the file name, not in a request-keyed sidecar, because marker
# density is NEGOTIABLE: a cache at thin e serves any request for thin >= e by
# taking every (thin %/% e)-th column. A glob for the densest match is the only
# scheme that says "denser than you asked for is a hit".
#
# The cached matrix keeps the VCF's own sample names. Synonym relabelling and
# sample selection happen when it is served, so the entry does not depend on who
# asked for it.

.mk_code <- function(marker_key) if (marker_key == "id") "id" else "cp"

.dosage_dir <- function(cfg) geno_cache_dir(cfg, "dosage")

.stat_path <- function(cfg, pid) {
  file.path(geno_cache_dir(cfg, "stat"), paste0("stat_", pid, ".rds"))
}

.project_stat <- function(cfg, pid) {
  p <- .stat_path(cfg, pid)
  if (!file.exists(p)) return(NULL)
  st <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.list(st)) st else NULL
}

# The densest thin whose dense integer matrix (4 bytes a cell) fits the budget.
.budget_thin <- function(n_samples, n_markers, budget_bytes) {
  # as.numeric: n_samples * n_markers overflows a 32-bit integer on big panels.
  max(1, ceiling(as.numeric(n_samples) * as.numeric(n_markers) * 4 / max(1, budget_bytes)))
}

.parse_dosage_name <- function(paths) {
  nm <- basename(paths)
  thin <- ifelse(grepl("_thin[0-9]+", nm),
                 as.integer(sub(".*_thin([0-9]+).*", "\\1", nm)), 1L)
  sz <- as.numeric(sub(".*_sz([0-9]+)\\.rds$", "\\1", nm))
  data.frame(path = paths, thin = thin, sz = sz, stringsAsFactors = FALSE)
}

# The densest cached dosage for a project, or NULL. The `_sz` field is checked
# against the size recorded when the project was last parsed: an entry parsed
# from a DIFFERENT download is stale, not a tie. (The optimizer wrote `_sz` but
# never read it back, so two sizes for one project were picked between
# arbitrarily.)
.find_densest_dosage <- function(cfg, pid, marker_key) {
  pat <- paste0("^dosage_", .re_escape(pid), "_", .mk_code(marker_key),
                "(_thin[0-9]+)?_sz[0-9]+\\.rds$")
  hits <- list.files(.dosage_dir(cfg), pattern = pat, full.names = TRUE)
  if (!length(hits)) return(NULL)
  d <- .parse_dosage_name(hits)
  st <- .project_stat(cfg, pid)
  if (!is.null(st$source_size)) d <- d[d$sz == st$source_size, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d[which.min(d$thin), , drop = FALSE]
}

#' Dosage matrix for a whole genotyping project
#'
#' Downloads and parses the project's archived VCF once, caches the whole
#' project at the densest thinning `cfg$dosage_budget_bytes` allows, and serves
#' later requests from that cache: a coarser `thin` is a column subset, never a
#' new download. A cache thinned on a smaller machine is re-downloaded when this
#' machine's budget affords denser. A complete archive that is not a usable VCF
#' is remembered and not retried; delete its `unparseable/` entry to retry.
#'
#' Parsing always uses the streaming parser, whose memory use is bounded.
#'
#' @param conn A BrAPI connection.
#' @param project_id A genotyping project DbId.
#' @param cfg A [geno_config()].
#' @param keep_samples Primary names to keep; `NULL` keeps the whole project,
#'   which is what marker QC and allele frequencies need.
#' @param thin Keep every `thin`-th marker (at least as dense as asked).
#' @param alias_lookup Alias-to-primary lookup applied to sample names.
#' @param file_name Which archived file to use, when the project has more than
#'   one.
#' @return An accessions x markers integer matrix, or `NULL`.
#' @export
get_dosage <- function(conn, project_id, cfg, keep_samples = NULL, thin = 1L,
                       alias_lookup = character(0), file_name = NULL) {
  .check_cfg(cfg)
  pid  <- as.character(project_id)
  thin <- max(1L, as.integer(thin))
  if (.neg_hit(cfg, pid)) return(NULL)

  serve <- function(full, e) {
    if (is.null(full)) return(NULL)
    k <- max(1L, as.integer(floor(thin / e)))
    if (k > 1L) full <- full[, seq(1L, ncol(full), by = k), drop = FALSE]
    rownames(full) <- .canonical(rownames(full), alias_lookup)
    if (is.null(keep_samples)) return(full)
    keep <- intersect(rownames(full), as.character(keep_samples))
    if (!length(keep)) NULL else full[keep, , drop = FALSE]
  }
  # The cache, if it is at least as dense as this machine's budget wants.
  dense_enough <- function() {
    cd <- .find_densest_dosage(cfg, pid, cfg$marker_key)
    if (is.null(cd)) return(NULL)
    ideal <- cd$thin
    st <- .project_stat(cfg, pid)
    if (cd$thin > 1L && !is.null(st)) {
      ideal <- .budget_thin(st$n_samples, st$n_markers, cfg$dosage_budget_bytes)
    }
    if (ideal >= cd$thin) cd else NULL
  }
  serve_cached <- function(cd) {
    if (is.null(cd)) return(NULL)
    .note_cache(cfg, cd$path)
    serve(readRDS(cd$path), cd$thin)
  }

  hit <- dense_enough()
  if (!is.null(hit)) return(serve_cached(hit))
  coarse <- .find_densest_dosage(cfg, pid, cfg$marker_key)
  if (!is.null(coarse)) {
    .note_rebuild(coarse$path, sprintf(
      "cached at every %dth marker, but this budget affords denser -- re-downloading",
      coarse$thin))
  }
  .with_lock(cfg, paste0("dosage_", pid),
    ready    = function() !is.null(dense_enough()),
    on_ready = function() serve_cached(dense_enough()),
    expr     = {
      hit <- dense_enough()
      if (!is.null(hit)) serve_cached(hit)
      else .fetch_project_dosage(conn, pid, cfg, serve, file_name)
    })
}

.fetch_project_dosage <- function(conn, pid, cfg, serve, file_name) {
  got <- .download_project_vcf(conn, pid, cfg, file_name)
  path <- got$path
  cleanup <- function() if (got$transient) unlink(path)

  st <- tryCatch(vcf_stat(path), error = function(e) e)
  if (inherits(st, "error")) {
    .neg_mark(cfg, pid, conditionMessage(st))
    cleanup()
    return(NULL)
  }
  size <- file.size(path)
  e <- .budget_thin(st$n_samples, st$n_markers, cfg$dosage_budget_bytes)
  if (!is.finite(e) || e < 1) {
    .neg_mark(cfg, pid, "could not size the VCF")
    cleanup()
    return(NULL)
  }
  e <- as.integer(e)
  if (e > 1L) {
    .note(cfg, sprintf(
      "  project %s: %d markers x %d samples exceeds the %s budget; caching every %dth marker",
      pid, st$n_markers, st$n_samples, .fmt_bytes(cfg$dosage_budget_bytes), e))
  }
  old <- .find_densest_dosage(cfg, pid, cfg$marker_key)
  d <- vcf_to_dosage(path, NULL, thin = e, marker_key = cfg$marker_key, parser = "stream")
  if (is.null(d)) {
    .neg_mark(cfg, pid, "no usable genotypes")
    cleanup()
    return(NULL)
  }
  attr(d, "marker_key") <- NULL
  tag <- if (e > 1L) paste0("_thin", e) else ""
  new_path <- file.path(.dosage_dir(cfg), sprintf("dosage_%s_%s%s_sz%.0f.rds",
                                                  pid, .mk_code(cfg$marker_key), tag, size))
  .atomic_save(d, new_path)
  .atomic_save(list(n_samples = st$n_samples, n_markers = st$n_markers,
                    source_size = size, when = Sys.time()), .stat_path(cfg, pid))
  # Remove what this parse supersedes only AFTER the new file is in place, so a
  # concurrent reader never finds no cache and starts a download of its own.
  if (!is.null(old) && !identical(normalizePath(old$path, mustWork = FALSE),
                                  normalizePath(new_path, mustWork = FALSE))) {
    unlink(old$path)
  }
  cleanup()
  serve(d, e)
}

# Resolve the project's archived file and download it. A file already in the
# cache (typically fetched by the protocol tier) is reused and left in place;
# one downloaded here is transient and removed after parsing.
.download_project_vcf <- function(conn, pid, cfg, file_name) {
  arch <- tryCatch(conn$vcf_archived_list(genotyping_project_id = as.integer(pid)),
                   error = function(e) NULL)
  if (!is.data.frame(arch) || !nrow(arch)) {
    stop("project ", pid, " has no archived VCF on ", cfg$db_name, call. = FALSE)
  }
  if (!is.null(file_name)) arch <- arch[arch$file_name == file_name, , drop = FALSE]
  if (nrow(arch) != 1) {
    stop("project ", pid, " has ", nrow(arch), " matching archived files (",
         paste(arch$file_name, collapse = ", "),
         "); name one with `file_name`.", call. = FALSE)
  }
  dest <- .vcf_path(cfg, arch$protocol_id[1], pid)
  if (file.exists(dest) && file.size(dest) > 0 && .vcf_complete(dest)) {
    return(list(path = dest, transient = FALSE))
  }
  if (.recently_failed(dest, cfg)) {
    stop("project ", pid, ": its download failed within the last ",
         cfg$retry_failed_after_days, " day(s)", call. = FALSE)
  }
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  ok <- .download_one(conn, arch, 1L, dest, arch$protocol_id[1], cfg)
  if (!isTRUE(ok)) {
    stop("could not download project ", pid, " (will retry next run)", call. = FALSE)
  }
  list(path = dest, transient = TRUE)
}
