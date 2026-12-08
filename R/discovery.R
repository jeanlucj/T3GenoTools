# Asking the server which genotyping sources cover a set of accessions, and
# fetching their archived VCFs.
#
# The server surface is small and none of it is standard BrAPI -- these are
# Breedbase extensions exposed as methods of the BrAPI.R connection object:
#
#   conn$filter_geno_protocols(ids) / conn$filter_geno_projects(ids)
#       rank protocols / projects by how many of `ids` (germplasmDbIds) they cover
#   conn$wizard("genotyping_projects", list(accessions = names))
#       the same question asked of the search wizard, by germplasmName
#   conn$vcf_archived_list(genotyping_protocol_id =)
#       the archived VCF files of a protocol: one row per (project, file)
#   conn$vcf_archived(output =, genotyping_project_id =, file_name =)
#       download one of them
#
# Anything with those methods works as `conn` -- including the plain lists the
# test suite builds -- so nothing here needs a live server to be exercised.
# NB BrAPI.R calls httr::timeout() unqualified, so a real connection needs httr
# attached (library(httr)) in the calling session.

.empty_coverage <- function() {
  tibble::tibble(rank = integer(), dbId = character(), name = character(),
                 n_covered = integer(), n_total = integer())
}

#' Parse a coverage ranking
#'
#' Turns the `$content` of a `filter_geno_protocols()` /
#' `filter_geno_projects()` response into a tibble, in the server's own ranking
#' order.
#'
#' @param content The response `$content`.
#' @param type `"protocol"` or `"project"`.
#' @return A tibble `(rank, dbId, name, n_covered, n_total)`; zero rows when
#'   nothing matched.
#' @export
coverage_table <- function(content, type = c("protocol", "project")) {
  type <- match.arg(type)
  res     <- content$results
  ranked  <- res$counts[[sprintf("ranked_genotyping_%ss", type)]]
  lookups <- res$lookups[[sprintf("genotyping_%ss", type)]]
  counts  <- res$counts[[sprintf("accessions_by_genotyping_%s", type)]]
  total   <- res$counts$accessions_total %||% NA_integer_
  if (is.null(ranked) || length(ranked) == 0) return(.empty_coverage())
  ids <- vapply(ranked, as.character, character(1))
  tibble::tibble(
    rank      = seq_along(ids),
    dbId      = ids,
    name      = vapply(ids, function(i) as.character(lookups[[i]] %||% NA_character_),
                       character(1), USE.NAMES = FALSE),
    n_covered = vapply(ids, function(i) as.integer(counts[[i]] %||% 0L),
                       integer(1), USE.NAMES = FALSE),
    n_total   = as.integer(total))
}

#' Which genotyping protocols or projects cover these accessions?
#'
#' Asks the server to rank them. Cached for `cfg$coverage_max_age_days`, because
#' the answer changes when new genotyping is loaded. The server's wrapper errors
#' when nothing matches; that is returned as a zero-row tibble.
#'
#' @param conn A BrAPI connection (or anything with the methods listed in the
#'   file header).
#' @param germplasm_db_ids Accessions, as germplasmDbIds.
#' @param cfg A [geno_config()].
#' @param type `"protocol"` or `"project"`.
#' @param refresh Ignore the cache.
#' @return A coverage tibble, see [coverage_table()].
#' @export
find_geno_sources <- function(conn, germplasm_db_ids, cfg,
                              type = c("protocol", "project"), refresh = FALSE) {
  .check_cfg(cfg)
  type <- match.arg(type)
  ids  <- unique(as.character(germplasm_db_ids[!is.na(germplasm_db_ids)]))
  if (!length(ids)) return(.empty_coverage())
  key <- cache_key(db_name = cfg$db_name, type = type, germplasm_db_ids = ids)
  dir <- geno_cache_dir(cfg, "coverage")
  # explain = FALSE: a different accession set is a different question, not a
  # rebuild of this one, so a diff against it would only be noise.
  hit <- keyed_read(dir, paste0("coverage_", type), key, cfg, refresh,
                    max_age_days = cfg$coverage_max_age_days, explain = FALSE)
  if (!is.null(hit)) return(hit)

  fn <- if (type == "protocol") conn$filter_geno_protocols else conn$filter_geno_projects
  if (!is.function(fn)) {
    stop("the connection has no filter_geno_", type, "s() method.", call. = FALSE)
  }
  out <- tryCatch(fn(ids), error = function(e) NULL)
  tab <- if (is.null(out)) .empty_coverage() else coverage_table(out$content, type)
  # A failed call looks exactly like "nothing covers these" -- never cache it.
  if (!is.null(out)) keyed_write(dir, paste0("coverage_", type), key, tab)
  tab
}

#' Genotyping projects covering accessions, via the search wizard
#'
#' The optimizer's route: asks by germplasmName, in batches. Not cached -- the
#' key would be an arbitrary accession set that almost never recurs.
#'
#' @param conn A BrAPI connection with a `$wizard()` method.
#' @param accession_names germplasmNames.
#' @param batch_size Accessions per request.
#' @return Character vector of genotyping project DbIds.
#' @export
projects_for_accessions <- function(conn, accession_names, batch_size = 500L) {
  acc <- unique(as.character(accession_names[!is.na(accession_names)]))
  if (!length(acc)) return(character())
  batches <- split(acc, ceiling(seq_along(acc) / batch_size))
  ids <- unlist(lapply(batches, function(b) {
    w <- tryCatch(conn$wizard("genotyping_projects", list(accessions = b)),
                  error = function(e) NULL)
    if (is.null(w)) character() else as.character(w$data$ids)
  }), use.names = FALSE)
  unique(stats::na.omit(ids))
}

#' Accessions genotyped in a project
#'
#' Cached for 30 days.
#'
#' @param conn A BrAPI connection with a `$wizard()` method.
#' @param project_id A genotyping project DbId.
#' @param cfg A [geno_config()].
#' @param refresh Ignore the cache.
#' @return Character vector of germplasmNames.
#' @export
project_accessions <- function(conn, project_id, cfg, refresh = FALSE) {
  .check_cfg(cfg)
  pid  <- as.character(project_id)
  path <- file.path(geno_cache_dir(cfg, "proj_acc"), paste0("proj_acc_", pid, ".rds"))
  hit  <- .ttl_read(path, 30, refresh)
  if (!is.null(hit)) return(hit)
  w <- tryCatch(conn$wizard("accessions", list(genotyping_projects = list(pid))),
                error = function(e) NULL)
  nm <- if (is.null(w)) character() else as.character(w$data$names)
  # An empty answer is indistinguishable from a failed call: keep only real ones.
  if (length(nm)) .atomic_save(nm, path)
  nm
}

#' The archived VCF files of a protocol
#'
#' Cached for `cfg$coverage_max_age_days`.
#'
#' @param conn A BrAPI connection.
#' @param protocol_id A genotyping protocol DbId.
#' @param cfg A [geno_config()].
#' @param refresh Ignore the cache.
#' @return A data frame with at least `project_id` and `file_name`; zero rows if
#'   the protocol has none.
#' @export
archived_files <- function(conn, protocol_id, cfg, refresh = FALSE) {
  .check_cfg(cfg)
  pid  <- as.character(protocol_id)
  path <- file.path(geno_cache_dir(cfg, "archive"), paste0("archive_", pid, ".rds"))
  hit  <- .ttl_read(path, cfg$coverage_max_age_days, refresh)
  if (!is.null(hit)) return(hit)
  arch <- tryCatch(conn$vcf_archived_list(genotyping_protocol_id = as.integer(pid)),
                   error = function(e) NULL)
  if (!is.data.frame(arch)) {
    return(data.frame(project_id = character(), file_name = character()))
  }
  if (nrow(arch)) .atomic_save(arch, path)
  arch
}

# Remembered download failures. Transient by nature (unlike unparseable/), so
# they expire; but some archives fail every time and each attempt can take an
# hour, so they are not retried on every run.
.failed_path <- function(dest) {
  file.path(dirname(dirname(dest)), "failed", paste0("failed_", basename(dest), ".rds"))
}

.recently_failed <- function(dest, cfg) {
  f <- .failed_path(dest)
  if (!file.exists(f)) return(FALSE)
  age <- as.numeric(difftime(Sys.time(), file.info(f)$mtime, units = "days"))
  age < cfg$retry_failed_after_days
}

.vcf_path <- function(cfg, protocol_id, project_id) {
  file.path(geno_cache_dir(cfg, "vcf"),
            paste0("proto", protocol_id, "_proj", project_id, ".vcf"))
}

#' Download a protocol's archived VCFs into the cache
#'
#' A file already present and non-empty is not downloaded again. A download
#' that fails is warned about and skipped, so one oversized archive cannot abort
#' a run over every covering protocol. Each file is downloaded under a lock, so
#' two processes sharing the cache do not download it twice.
#'
#' @param conn A BrAPI connection.
#' @param protocol_id A genotyping protocol DbId.
#' @param cfg A [geno_config()].
#' @param refresh Re-list the protocol's files (not re-download them).
#' @return Paths of the protocol's VCFs in the cache.
#' @export
download_protocol_vcfs <- function(conn, protocol_id, cfg, refresh = FALSE) {
  .check_cfg(cfg)
  arch <- archived_files(conn, protocol_id, cfg, refresh)
  if (!nrow(arch)) return(character(0))
  dir.create(geno_cache_dir(cfg, "vcf"), showWarnings = FALSE, recursive = TRUE)
  have <- function(p) file.exists(p) && file.size(p) > 0

  paths <- character(0)
  pb <- .pb_start(cfg, nrow(arch), paste0("protocol ", protocol_id, ": VCF files"))
  for (i in seq_len(nrow(arch))) {
    dest <- .vcf_path(cfg, protocol_id, arch$project_id[i])
    if (!refresh && !have(dest) && .recently_failed(dest, cfg)) {
      message("Skipping project ", arch$project_id[i], " of protocol ", protocol_id,
              ": its download failed within the last ", cfg$retry_failed_after_days,
              " day(s) (refresh = TRUE retries).")
      .pb_tick(pb)
      next
    }
    ok <- .with_lock(cfg, basename(dest),
      ready    = function() have(dest),
      on_ready = function() TRUE,
      expr     = {
        if (have(dest)) TRUE else .download_one(conn, arch, i, dest, protocol_id, cfg)
      })
    if (isTRUE(ok)) paths <- c(paths, dest)
    .pb_tick(pb)
  }
  .pb_done(pb)
  paths
}

.download_one <- function(conn, arch, i, dest, protocol_id, cfg) {
  .note(cfg, "  downloading protocol ", protocol_id, " project ", arch$project_id[i],
        " (", i, "/", nrow(arch), "); large GBS files may take a while ...")
  # Download to a temporary name and rename, so a reader never sees a partial file.
  tmp <- file.path(dirname(dest), sprintf(".tmp%d_%s", Sys.getpid(), basename(dest)))
  on.exit(unlink(tmp), add = TRUE)
  for (attempt in seq_len(cfg$download_tries)) {
    # Always name protocol, project AND file. BrAPI.R prompts with readline()
    # whenever more than one archived file matches, and in a batch session that
    # prompt returns "" forever -- the call never comes back.
    ok <- tryCatch({
      conn$vcf_archived(output = tmp,
                        genotyping_protocol_id = as.integer(protocol_id),
                        genotyping_project_id = as.integer(arch$project_id[i]),
                        file_name = arch$file_name[i])
      TRUE
    }, error = function(e) FALSE)
    # Completeness, not just size: BrAPI.R only *warns* on an HTTP error and
    # writes the server's error page into `output`, which is non-empty.
    if (ok && file.exists(tmp) && file.size(tmp) > 0 && .vcf_complete(tmp)) {
      file.rename(tmp, dest)
      unlink(.failed_path(dest))
      .note(cfg, "  project ", arch$project_id[i], ": ", .fmt_bytes(file.size(dest)))
      return(TRUE)
    }
    unlink(tmp)
    if (attempt < cfg$download_tries) Sys.sleep(2^attempt)
  }
  .atomic_save(list(when = Sys.time(), tries = cfg$download_tries), .failed_path(dest))
  warning("Skipping project ", arch$project_id[i], " of protocol ", protocol_id,
          " (download failed or incomplete; the archive may be too large). ",
          "Not retried for ", cfg$retry_failed_after_days, " day(s).",
          call. = FALSE)
  FALSE
}

#' Alias-to-primary lookup for a set of accessions
#'
#' Maps every known alias of `names` -- each primary name to itself, and each
#' synonym to its primary -- so that a VCF sample carrying a demoted preliminary
#' line name is recognized as the accession that was asked for.
#'
#' It reads `T3BrapiHelpers::t3_alias_lookup()`, which derives the map from the
#' one whole-database germplasm table in the shared cache's `germplasm/` tier.
#' There is no `synonyms/` tier any more: it was a request-keyed subset of that
#' table, which is how one repository's synonym map and another's came to
#' disagree about the same accession -- and why fixing the lookup fixed nothing
#' already cached. One table, one fix.
#'
#' Degrades to an empty lookup, i.e. exact-name matching, when synonyms are
#' switched off, when the connection cannot query germplasm (as in offline
#' tests), or when the lookup fails; a synonym hiccup should not abort
#' genotyping. A database that has no cached table and no way to download one
#' falls back to the per-name search, which needs no whole-database pull.
#'
#' @param conn A BrAPI connection.
#' @param names Primary accession names.
#' @param cfg A [geno_config()].
#' @param refresh Re-download the germplasm table.
#' @return A named character vector (names = aliases, values = primaries).
#' @export
build_alias_lookup <- function(conn, names, cfg, refresh = FALSE) {
  .check_cfg(cfg)
  if (!cfg$use_synonyms) return(character(0))
  if (!is.function(conn$get) && !is.function(conn$search)) {
    .note(cfg, "  connection cannot query germplasm; skipping synonym lookup")
    return(character(0))
  }
  names <- unique(as.character(names))
  names <- names[!is.na(names) & nzchar(names)]
  if (!length(names)) return(character(0))

  lk <- tryCatch(
    T3BrapiHelpers::t3_alias_lookup(
      cfg$db_name, brapi_connection = conn, germplasm_names = names,
      refresh = refresh, max_age_days = cfg$germplasm_max_age_days,
      cache_root = cfg$cache_root, verbose = cfg$progress),
    error = function(e) {
      .note(cfg, "  shared germplasm table unavailable (", conditionMessage(e),
            "); asking for these accessions' synonyms instead")
      NULL
    })
  if (is.null(lk) && is.function(conn$search)) {
    lk <- tryCatch(
      T3BrapiHelpers::build_synonym_lookup(names, brapi_connection = conn,
                                           verbose = cfg$progress),
      error = function(e) {
        warning("Synonym lookup failed (", conditionMessage(e),
                "); falling back to exact-name matching.", call. = FALSE)
        NULL
      })
  }
  if (is.null(lk)) return(character(0))
  .note(cfg, sprintf("  synonym map: %d aliases over %d accessions (%d synonyms)",
                     length(lk), length(names), sum(names(lk) != unname(lk))))
  lk
}
