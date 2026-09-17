# Pedigree relationship matrices as extra EM partials.
#
# A pedigree matrix can stitch together marker panels that share no accessions at
# all -- the case where combining panels matters most, and the one where a
# marker-only combine degenerates to block-diagonal.
#
# The matrices come from the sibling project BrAPI_pedigree_relmat, whose output
# for a database is a directory named after it (e.g. output/T3_Oat/) holding:
#   <id>_group<N>.csv          germplasmDbId_i, germplasmDbId_j, relationship
#                              (upper triangle + diagonal)
#   <id>_pedigree_groups.rds   named list: group<N> -> germplasmDbId vector
# and, NEXT TO that directory:
#   germplasm_cache_<id>.rds   list of BrAPI germplasm records
#                              ($germplasmDbId, $germplasmName)
# where <id> is the directory's own name. A MISSING companion degrades
# gracefully; a present-but-malformed one is a contract violation and fails
# loudly, rather than silently building a wrong or empty matrix.

.pedigree_contract_error <- function(file, detail) {
  stop("Unexpected shape in BrAPI_pedigree_relmat output '", file, "': ", detail,
       "\n  That project's output contract may have changed; see ?pedigree_partials.",
       call. = FALSE)
}

.require_pedigree_cols <- function(d, csv) {
  req <- c("germplasmDbId_i", "germplasmDbId_j", "relationship")
  if (!all(req %in% names(d))) {
    .pedigree_contract_error(csv, paste0(
      "missing column(s) ", paste(setdiff(req, names(d)), collapse = ", "),
      "; expected ", paste(req, collapse = ", "), "."))
  }
  invisible(d)
}

.read_ped_csv <- function(csv) {
  # Every column as character, so ids survive exactly as written: a double parse
  # turns a round-number dbId into "1e+06" and breaks matching.
  readr::read_csv(csv, show_col_types = FALSE, progress = FALSE,
                  col_types = readr::cols(.default = readr::col_character()))
}

#' Read one pedigree group as a dense matrix
#'
#' When `keep_dbids` is given, the triplets are filtered to pairs with *both*
#' ends kept before the matrix is allocated, so a large group is never
#' materialized whole.
#'
#' @param csv A `<id>_group<N>.csv` file.
#' @param keep_dbids germplasmDbIds to keep; `NULL` keeps all.
#' @return A symmetric matrix named by germplasmDbId (possibly 0 x 0).
#' @export
read_pedigree_group <- function(csv, keep_dbids = NULL) {
  d <- .read_ped_csv(csv)
  .require_pedigree_cols(d, csv)
  d$relationship <- as.numeric(d$relationship)
  if (!is.null(keep_dbids)) {
    d <- d[d$germplasmDbId_i %in% keep_dbids & d$germplasmDbId_j %in% keep_dbids, ,
           drop = FALSE]
  }
  ids <- union(d$germplasmDbId_i, d$germplasmDbId_j)
  A <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  i <- match(d$germplasmDbId_i, ids)
  j <- match(d$germplasmDbId_j, ids)
  A[cbind(i, j)] <- d$relationship
  A[cbind(j, i)] <- d$relationship
  A
}

#' germplasmDbId to germplasmName, for every pedigree accession
#'
#' Read from the `germplasm_cache_<id>.rds` that `BrAPI_pedigree_relmat` writes
#' next to `pedigree_dir`. This is what lets an accession nobody phenotyped be
#' recognized as a pedigree bridge: pedigree files are keyed by germplasmDbId,
#' VCF samples by germplasmName.
#'
#' @param pedigree_dir The pedigree output directory, or `NULL`.
#' @return A named character vector (names = dbIds); empty when there is no
#'   cache.
#' @export
germplasm_name_map <- function(pedigree_dir) {
  if (is.null(pedigree_dir)) return(character(0))
  cache <- file.path(dirname(pedigree_dir),
                     paste0("germplasm_cache_", basename(pedigree_dir), ".rds"))
  if (!file.exists(cache)) {
    message("Germplasm cache not found (", cache,
            "); pedigree bridges limited to requested accessions.")
    return(character(0))
  }
  recs <- readRDS(cache)
  if (!is.list(recs) || is.data.frame(recs) || !length(recs) ||
      !is.list(recs[[1]]) ||
      !all(c("germplasmDbId", "germplasmName") %in% names(recs[[1]]))) {
    .pedigree_contract_error(cache, paste0(
      "not a non-empty list of BrAPI germplasm records with ",
      "$germplasmDbId / $germplasmName."))
  }
  ids <- vapply(recs, function(r) as.character(r$germplasmDbId %||% NA), character(1))
  nms <- vapply(recs, function(r) as.character(r$germplasmName %||% NA), character(1))
  ok  <- !is.na(ids) & !is.na(nms)
  stats::setNames(nms[ok], ids[ok])
}

#' Resolve accession names to germplasmDbIds via the pedigree cache
#'
#' The first dbId wins for a name that is not unique. Names that cannot be
#' resolved are reported; they can still be used if a selected source carries
#' them as a VCF sample.
#'
#' @param names germplasmNames.
#' @param pedigree_dir The pedigree output directory, or `NULL`.
#' @return A tibble `(germplasmDbId, germplasmName)`.
#' @export
resolve_names_to_dbids <- function(names, pedigree_dir) {
  none <- tibble::tibble(germplasmDbId = character(), germplasmName = character())
  names <- unique(names[!is.na(names)])
  if (!length(names)) return(none)
  d2n <- germplasm_name_map(pedigree_dir)
  if (!length(d2n)) return(none)
  n2d <- d2n[!duplicated(d2n)]
  n2d <- stats::setNames(names(n2d), unname(n2d))
  hit  <- names[names %in% names(n2d)]
  miss <- setdiff(names, hit)
  if (length(miss)) {
    message(length(miss), " accession name(s) could not be resolved to a germplasmDbId ",
            "(used only if present in a selected source by name): ",
            paste(utils::head(miss, 10), collapse = ", "),
            if (length(miss) > 10) ", ..." else "")
  }
  tibble::tibble(germplasmDbId = unname(n2d[hit]), germplasmName = hit)
}

#' Membership of each pedigree group
#'
#' Read from the cheap `<id>_pedigree_groups.rds` rather than the group CSVs,
#' which can exceed 1 GB; a group missing from it falls back to its CSV.
#'
#' @param pedigree_dir The pedigree output directory, or `NULL`.
#' @return A list named by CSV path, each a germplasmDbId vector.
#' @export
pedigree_group_members <- function(pedigree_dir) {
  if (is.null(pedigree_dir) || !dir.exists(pedigree_dir)) {
    if (!is.null(pedigree_dir)) {
      message("Pedigree dir not found (", pedigree_dir, "); skipping pedigree stitch.")
    }
    return(list())
  }
  csvs <- list.files(pedigree_dir, pattern = "_group\\d+\\.csv$", full.names = TRUE)
  groups_rds <- file.path(pedigree_dir,
                          paste0(basename(pedigree_dir), "_pedigree_groups.rds"))
  groups <- list()
  if (file.exists(groups_rds)) {
    groups <- readRDS(groups_rds)
    if (!is.list(groups) || is.null(names(groups))) {
      .pedigree_contract_error(groups_rds, paste0(
        "not a named list of germplasmDbId vectors (elements named 'group<N>')."))
    }
  }
  stats::setNames(lapply(csvs, function(csv) {
    key <- sub("^.*_(group\\d+)\\.csv$", "\\1", basename(csv))
    ids <- groups[[key]]
    if (is.null(ids)) {
      d <- .read_ped_csv(csv)
      .require_pedigree_cols(d, csv)
      ids <- union(d$germplasmDbId_i, d$germplasmDbId_j)
    }
    as.character(ids)
  }), csvs)
}

#' Standardized pedigree partials
#'
#' One partial per group that overlaps `keep_names`, densified only over that
#' overlap, relabelled by germplasmName and standardized to a unit mean
#' diagonal. germplasmNames are not guaranteed unique in T3; a name seen twice
#' keeps its first dbId.
#'
#' @param group_members From [pedigree_group_members()].
#' @param dbid_to_name From [germplasm_name_map()], overlaid with the caller's
#'   own accessions.
#' @param keep_names Accessions (and bridges) to keep.
#' @param cfg Optional [geno_config()], for progress reporting.
#' @return A list of standardized matrices.
#' @export
pedigree_partials <- function(group_members, dbid_to_name, keep_names, cfg = NULL) {
  partials <- list()
  pb <- .pb_start(cfg, length(group_members), "Pedigree: groups")
  for (csv in names(group_members)) {
    .pb_tick(pb)
    dbids <- group_members[[csv]]
    nm    <- dbid_to_name[dbids]
    keep_dbids <- dbids[!is.na(nm) & nm %in% keep_names]
    if (length(keep_dbids) < 2) next
    A <- read_pedigree_group(csv, keep_dbids)
    if (nrow(A) < 2) next
    nm2  <- unname(dbid_to_name[rownames(A)])
    keep <- !is.na(nm2) & !duplicated(nm2)
    A <- A[keep, keep, drop = FALSE]
    if (nrow(A) < 2) next
    rownames(A) <- colnames(A) <- nm2[keep]
    partials[[length(partials) + 1L]] <- standardize_grm(A)
  }
  .pb_done(pb)
  message("Pedigree: ", if (length(partials)) length(partials) else "no",
          " group matrix(es) overlap the requested accessions/bridges.")
  partials
}
