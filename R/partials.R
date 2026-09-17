# The two tiers of building a relationship matrix.
#
#   build_partials()   EXPENSIVE: download, parse, QC, impute and build one
#                      standardized GRM per covering protocol, plus pedigree
#                      partials. Cached per protocol.
#   combine_partials() CHEAP: weight the partials by EM degrees of freedom and
#                      combine them; then subset and inject. The combine is cached;
#                      the subset/inject that follows is not, because it is nearly
#                      free -- which is what makes a changed target set cheap.
#
# The split is the "design note worth borrowing" of the optimizer's
# EM_COMBINE_COMPARISON.md: a combine can be re-run under different degrees of
# freedom without rebuilding anything.
#
# Ported from BrAPI_pipeline_for_selection/code/04_find_genotyping.R
# (.genotype_partials, .protocol_grm, .protocol_key, .combine_to_G, .em_combine).

.clean_accessions <- function(a) {
  if (is.null(a) || !nrow(a)) {
    return(tibble::tibble(germplasmDbId = character(), germplasmName = character()))
  }
  out <- tibble::tibble(germplasmDbId = as.character(a$germplasmDbId),
                        germplasmName = as.character(a$germplasmName))
  dplyr::distinct(out[!is.na(out$germplasmDbId), , drop = FALSE])
}

#' The request key of one protocol's partial GRM
#'
#' The accession component is `relevant` -- the requested accessions *this
#' protocol carries* -- not the whole request. The partial's panel is built from
#' exactly that intersection, so keying on the whole request would rebuild every
#' protocol whenever an accession was added anywhere.
#'
#' `db_name` is part of the key: protocol ids repeat across T3 instances.
#'
#' @param pid Protocol DbId.
#' @param files The protocol's VCF paths.
#' @param keep_samples Requested accessions plus bridges.
#' @param all_samples Every sample the protocol carries.
#' @param n_aliases Size of the alias lookup in force.
#' @param cfg A [geno_config()].
#' @return A [cache_key()].
#' @export
protocol_key <- function(pid, files, keep_samples, all_samples, n_aliases, cfg) {
  .protocol_key_parts(cfg, pid, file_stamp(files), intersect(keep_samples, all_samples),
                      length(all_samples), n_aliases)
}

# The one place a protocol key is assembled. migrate_cache() calls it too, with
# the values recorded in an old key, so that a migrated partial hashes to exactly
# the entry build_partials() will look for. Field order matters to the hash.
.protocol_key_parts <- function(cfg, pid, files_stamp, relevant, n_all_samples, n_aliases) {
  cache_key(db_name       = cfg$db_name,
            protocol      = as.character(pid),
            files         = files_stamp,
            relevant      = relevant,
            n_all_samples = n_all_samples,
            panel_min     = cfg$panel_min,
            max_missing   = cfg$max_missing,
            min_maf       = cfg$min_maf,
            impute        = cfg$impute,
            density       = cfg$target_density,
            seed          = cfg$seed,
            aliases       = n_aliases,
            marker_key    = cfg$marker_key,
            parser        = cfg$parser,
            ridge         = cfg$ridge,
            ridge_order   = cfg$ridge_order)
}

.pedigree_key <- function(cfg, groups_stamp, keep, ped_dir_name) {
  cache_key(db_name = cfg$db_name, groups = groups_stamp, keep = keep,
            ped_dir = ped_dir_name)
}

# A per-protocol seed. The pipeline seeded once and drew each protocol's filler
# panel in turn, so a protocol served from cache skipped its draw and every later
# protocol's panel depended on what happened to be cached -- a rebuild could not
# reproduce a cached partial. Seeding each protocol from (seed, protocol id) makes
# every partial reproducible on its own.
.protocol_seed <- function(seed, pid) {
  h <- strtoi(substr(stable_hash(list(as.numeric(seed), as.character(pid))), 1, 7), 16L)
  as.integer(h %% .Machine$integer.max)
}

#' Build one protocol's partial GRM
#'
#' Imputation and the VanRaden GRM are estimated on a panel of at least
#' `cfg$panel_min` accessions -- every relevant accession the protocol carries,
#' filled up with ones nobody asked about -- and the GRM is then cut back to the
#' relevant accessions. Estimated on the relevant handful alone, allele
#' frequencies are unstable and a diagonal measures little more than who else
#' happened to share the panel.
#'
#' @param files The protocol's VCF paths.
#' @param keep_samples Requested accessions plus bridges.
#' @param all_samples Every sample the protocol carries.
#' @param cfg A [geno_config()].
#' @param alias_lookup Alias-to-primary lookup.
#' @param pid Protocol id (seeds the filler draw, labels progress).
#' @return `list(dosage, grm, m_eff)`, or `NULL` when fewer than two relevant
#'   accessions survive.
#' @export
protocol_grm <- function(files, keep_samples, all_samples, cfg,
                         alias_lookup = character(0), pid = "") {
  relevant <- intersect(keep_samples, all_samples)
  if (length(relevant) < 2) return(NULL)
  cap          <- max(cfg$panel_min, length(relevant))
  non_relevant <- setdiff(all_samples, keep_samples)
  n_fill       <- min(length(non_relevant), cap - length(relevant))
  fill <- if (n_fill > 0) {
    withr::with_seed(.protocol_seed(cfg$seed, pid), sample(non_relevant, n_fill))
  } else {
    character(0)
  }
  panel <- union(relevant, fill)

  mats <- list()
  for (f in files) {
    m <- tryCatch(
      vcf_to_dosage(f, keep_samples = panel, target_density = cfg$target_density,
                    alias_lookup = alias_lookup, marker_key = cfg$marker_key,
                    parser = cfg$parser),
      error = function(e) {
        warning("parse failed: ", basename(f), " (", conditionMessage(e), ")",
                call. = FALSE)
        NULL
      })
    if (!is.null(m) && nrow(m) > 0 && ncol(m) > 0) mats[[length(mats) + 1L]] <- m
  }
  if (!length(mats)) return(NULL)
  .note(cfg, sprintf("  panel: %d relevant + %d filler = %d accessions",
                     length(relevant), length(fill), length(panel)))
  dosage <- qc_markers(merge_dosage(mats), cfg, label = paste("protocol", pid))
  if (nrow(dosage) < 2 || ncol(dosage) < 2) return(NULL)
  fin <- finalize_grm(dosage, relevant, cfg)
  if (is.null(fin)) return(NULL)
  keep <- rownames(fin$grm)
  list(dosage = dosage[keep, , drop = FALSE], grm = fin$grm, m_eff = fin$m_eff)
}

#' Build the partial relationship matrices for a set of accessions
#'
#' Finds every protocol covering the accessions, downloads their archived VCFs,
#' and builds one standardized GRM per protocol, plus pedigree partials. An
#' accession appearing in two or more partials -- two protocols, or a protocol
#' and a pedigree group -- is kept as a **bridge**, even if nobody asked for it:
#' bridges are how the EM learns relationships across panels.
#'
#' @param conn A BrAPI connection.
#' @param train_accessions Tibble `(germplasmDbId, germplasmName)`. Always
#'   present in the final matrix (see [combine_partials()]).
#' @param test_accessions Tibble of further accessions to predict, if possible.
#' @param test_names germplasmNames of further accessions; resolved to dbIds via
#'   the pedigree cache.
#' @param cfg A [geno_config()].
#' @param protocol_id `NULL` uses every covering protocol; an id uses only it.
#' @param pedigree_dir A `BrAPI_pedigree_relmat` output directory, or `NULL`.
#' @param refresh Rebuild every tier.
#' @return A `geno_partials` list: `proto_grms`, `proto_dosage`, `m_effs`,
#'   `used`, `ped_partials`, `target_names`, `force_names`, `protocols`,
#'   `projects`, `db_name`.
#' @export
build_partials <- function(conn, train_accessions, test_accessions = NULL,
                           test_names = NULL, cfg, protocol_id = NULL,
                           pedigree_dir = NULL, refresh = FALSE) {
  .check_cfg(cfg)
  train    <- .clean_accessions(train_accessions)
  test     <- .clean_accessions(test_accessions)
  resolved <- resolve_names_to_dbids(test_names, pedigree_dir)

  acc <- dplyr::distinct(dplyr::bind_rows(train, test, resolved))
  dbids        <- unique(acc$germplasmDbId)
  dbid_to_name <- stats::setNames(acc$germplasmName, acc$germplasmDbId)
  target_names <- unique(c(train$germplasmName, test$germplasmName,
                           resolved$germplasmName, test_names))
  target_names <- target_names[!is.na(target_names)]
  force_names  <- unique(train$germplasmName)

  alias_lookup <- build_alias_lookup(conn, target_names, cfg, refresh = refresh)

  .note(cfg, "Resolving genotyping coverage for ", length(dbids), " accessions ...")
  protocols <- find_geno_sources(conn, dbids, cfg, "protocol", refresh)
  projects  <- find_geno_sources(conn, dbids, cfg, "project", refresh)
  if (nrow(protocols) == 0) {
    stop("No genotyping protocol on ", cfg$db_name,
         " covers any of the supplied accessions.", call. = FALSE)
  }
  proto_ids <- if (is.null(protocol_id)) protocols$dbId[protocols$n_covered > 0]
               else as.character(protocol_id)
  .note(cfg, "  ", nrow(protocols), " covering protocol(s); using ", length(proto_ids))

  files_by_proto <- stats::setNames(
    lapply(proto_ids, function(p) download_protocol_vcfs(conn, p, cfg, refresh)),
    proto_ids)
  files_by_proto <- files_by_proto[lengths(files_by_proto) > 0]
  if (!length(files_by_proto)) {
    stop("Could not download any archived VCF for the selected protocol(s). ",
         "Try a single, smaller protocol via `protocol_id`.", call. = FALSE)
  }

  # Pedigree accessions are discovered up front, by name, so they can act as
  # bridges: the name map is widened with the pedigree germplasm cache, and each
  # group's membership is read cheaply, without densifying anything.
  ped_d2n <- germplasm_name_map(pedigree_dir)
  ped_d2n[names(dbid_to_name)] <- dbid_to_name       # our own names win
  ped_members <- pedigree_group_members(pedigree_dir)
  ped_group_names <- lapply(ped_members, function(ids) {
    nm <- ped_d2n[ids]
    unique(nm[!is.na(nm)])
  })

  samples_by_proto <- lapply(files_by_proto, function(fs) {
    unique(.canonical(unlist(lapply(fs, read_vcf_samples)), alias_lookup))
  })
  occ <- table(unlist(c(samples_by_proto, ped_group_names), use.names = FALSE))
  bridges      <- names(occ)[occ >= 2]
  keep_samples <- union(target_names, bridges)

  pdir <- geno_cache_dir(cfg, "partials")
  proto_grms <- list(); proto_dosage <- list(); m_effs <- numeric(0); used <- character(0)
  n_proto <- length(files_by_proto); i_proto <- 0L
  for (pid in names(files_by_proto)) {
    i_proto <- i_proto + 1L
    label <- paste0("protocol ", pid, " (", i_proto, "/", n_proto, ")")
    key <- protocol_key(pid, files_by_proto[[pid]], keep_samples,
                        samples_by_proto[[pid]], length(alias_lookup), cfg)
    stem <- paste0("proto", pid)
    res <- keyed_read(pdir, stem, key, cfg, refresh)
    if (is.null(res)) {
      .note(cfg, "Building GRM for ", label, " ...")
      res <- .with_lock(cfg, paste0("partial_", stem),
        # With refresh, nothing already on disk counts as done -- including the
        # entry this very call is about to replace.
        ready    = function() !refresh &&
          !is.null(keyed_read(pdir, stem, key, cfg, explain = FALSE)),
        on_ready = function() keyed_read(pdir, stem, key, cfg, explain = FALSE),
        expr     = {
          built <- protocol_grm(files_by_proto[[pid]], keep_samples,
                                samples_by_proto[[pid]], cfg, alias_lookup, pid)
          # A protocol with no usable markers is cached as such: re-deriving
          # "nothing" still costs a full parse of its VCFs.
          keyed_write(pdir, stem, key, built %||% list())
          built %||% list()
        })
    }
    if (!length(res)) {
      .note(cfg, "  ", label, ": no usable markers; skipping")
      next
    }
    proto_grms[[pid]]   <- res$grm
    proto_dosage[[pid]] <- res$dosage
    m_effs <- c(m_effs, res$m_eff)
    used   <- c(used, pid)
  }
  if (!length(proto_grms)) stop("No protocol produced a usable marker GRM.", call. = FALSE)

  # Densifying pedigree group CSVs (which run to ~1 GB) is slow enough to cache.
  ped_partials <- list()
  if (length(ped_members)) {
    ped_key <- .pedigree_key(cfg, file_stamp(names(ped_members)),
                             intersect(keep_samples,
                                       unlist(ped_group_names, use.names = FALSE)),
                             basename(pedigree_dir))
    ped_partials <- keyed_read(pdir, "pedigree", ped_key, cfg, refresh)
    if (is.null(ped_partials)) {
      ped_partials <- pedigree_partials(ped_members, ped_d2n, keep_samples, cfg)
      keyed_write(pdir, "pedigree", ped_key, ped_partials)
    }
  }

  structure(list(proto_grms = proto_grms, proto_dosage = proto_dosage,
                 m_effs = m_effs, used = used, ped_partials = ped_partials,
                 target_names = target_names, force_names = force_names,
                 protocols = protocols, projects = projects, db_name = cfg$db_name),
            class = "geno_partials")
}

#' The EM degrees of freedom for a set of partials
#'
#' Marker GRMs get their effective sample sizes re-centred by [center_dfs()];
#' pedigree partials get `pedigree_df`.
#'
#' @param parts From [build_partials()].
#' @param cfg A [geno_config()].
#' @return Numeric vector, marker partials first.
#' @export
partial_dfs <- function(parts, cfg) {
  c(center_dfs(parts$m_effs, cfg$grm_df_mean, cfg$grm_df_stdev),
    rep(cfg$pedigree_df, length(parts$ped_partials)))
}

#' Combine partials into one relationship matrix
#'
#' The EM combine runs over every variable -- targets *and* bridges -- and is
#' cached on a [stable_hash()] of each partial, the degrees of freedom and the EM
#' settings. The accession set is deliberately **not** in that key: the matrix
#' is then cut to the targets, and any training accession with neither
#' genotypes nor pedigree is injected (diagonal = the mean diagonal, zero
#' covariances, i.e. a prior-only line), and that step is cheap enough not to
#' cache. So a changed target set reuses the combine.
#'
#' The degrees of freedom enter the key as the derived vector, not as
#' `grm_df_mean`/`grm_df_stdev`: two settings that yield the same weights
#' should share a result.
#'
#' @param parts From [build_partials()].
#' @param cfg A [geno_config()]. Its `grm_df_mean`, `grm_df_stdev`,
#'   `pedigree_df` and `em_control` apply.
#' @param refresh Ignore the cached combine.
#' @return `list(G, markers)`. `markers` is the raw dosage matrix only when a
#'   single protocol was used, with no pedigree and no injection; otherwise
#'   `NULL`.
#' @export
combine_partials <- function(parts, cfg, refresh = FALSE) {
  .check_cfg(cfg)
  if (!identical(parts$db_name, cfg$db_name)) {
    stop("these partials were built for ", parts$db_name, ", not ", cfg$db_name,
         call. = FALSE)
  }
  df_all   <- partial_dfs(parts, cfg)
  partials <- c(unname(parts$proto_grms), parts$ped_partials)
  G <- .em_combine_cached(partials, df_all, cfg, refresh)

  keep <- intersect(parts$target_names, rownames(G))
  G <- G[keep, keep, drop = FALSE]
  inject <- setdiff(parts$force_names, rownames(G))
  if (length(inject)) {
    diag_val  <- if (nrow(G)) mean(diag(G)) else 1
    all_names <- c(rownames(G), inject)
    G2 <- matrix(0, length(all_names), length(all_names),
                 dimnames = list(all_names, all_names))
    if (nrow(G)) G2[rownames(G), colnames(G)] <- G
    G2[cbind(inject, inject)] <- diag_val
    G <- G2
    message("Injected ", length(inject), " ungenotyped/unpedigreed training ",
            "accession(s) into G (diag = ", round(diag_val, 3), ", off-diag = 0).")
  }

  markers <- NULL
  if (length(parts$used) == 1L && length(parts$ped_partials) == 0L && !length(inject)) {
    m <- parts$proto_dosage[[parts$used]]
    markers <- m[rownames(m) %in% rownames(G), , drop = FALSE]
  }
  list(G = G, markers = markers)
}

.em_combine_cached <- function(partials, df_all, cfg, refresh) {
  if (length(partials) == 1L) return(partials[[1]])
  ctl <- cfg$em_control
  # Built by hand rather than with cache_key(), which sorts vectors: here order
  # is meaning -- df[i] is the weight of partial i.
  key <- list(db_name    = cfg$db_name,
              partials   = vapply(partials, stable_hash, character(1)),
              df         = as.numeric(df_all),
              max_iter   = ctl$max_iter, tol = ctl$tol, eps = ctl$eps,
              symmetrize = ctl$symmetrize)
  dir <- geno_cache_dir(cfg, "grm")
  hit <- keyed_read(dir, "grm", key, cfg, refresh)
  if (!is.null(hit)) return(hit)
  .note(cfg, "EM-combining ", length(partials), " partial covariance(s) over ",
        length(unique(unlist(lapply(partials, colnames)))), " accessions ...")
  G <- combine_covariances(partials, df_all, ctl)
  keyed_write(dir, "grm", key, G)
  G
}

#' Genotyping sources and relationship matrix for a set of accessions
#'
#' The one-call entry point: [build_partials()] followed by
#' [combine_partials()]. It replaces `find_and_get_genotypes()` in
#' `BrAPI_pipeline_for_selection` and returns the same shape.
#'
#' @inheritParams build_partials
#' @return `list(protocols, projects, protocol_ids, G, markers)`. `G` is named
#'   by germplasmName and restricted to the training accessions plus whichever
#'   requested test accessions could be placed.
#' @export
build_grm <- function(conn, train_accessions, test_accessions = NULL, test_names = NULL,
                      cfg, protocol_id = NULL, pedigree_dir = NULL, refresh = FALSE) {
  parts <- build_partials(conn, train_accessions, test_accessions, test_names, cfg,
                          protocol_id, pedigree_dir, refresh)
  cm <- combine_partials(parts, cfg, refresh)
  list(protocols = parts$protocols, projects = parts$projects,
       protocol_ids = parts$used, G = cm$G, markers = cm$markers)
}
