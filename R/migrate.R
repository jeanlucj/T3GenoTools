# Bringing existing per-repository caches into the shared cache.
#
# Which database a file belongs to cannot be read off the file -- a DbId is just a
# number -- so it is ASSERTED by the caller, once per source directory.
#
# How files are brought over (`mode`):
#   "hardlink" (default) a second name for the same bytes. No extra disk, no
#              moment at which the old path is missing, and the old repository
#              keeps working untouched. Safe for any file its owner replaces by
#              writing a new file and renaming it (the optimizer does), or never
#              rewrites (downloaded VCFs).
#   "copy"     an independent copy.
#   "move"     rename; the old path disappears.
# Pipeline partials are always COPIED under "hardlink": the pipeline rewrites them
# in place (write_rds(value, path)), which would write straight through a hard
# link into the shared cache.

.migration_dir <- function(cfg) {
  file.path(geno_cache_root(cfg$cache_root), T3Cache::t3_cache_schema(),
            "_migration")
}

#' Bring an existing project cache into the shared cache
#'
#' Two layouts are understood:
#'
#' * `"pipeline"` -- `BrAPI_pipeline_for_selection/data/`: downloaded VCFs
#'   (`vcf_cache/`) and per-protocol partials plus the pedigree partial
#'   (`partials/`). Each partial's key is rebuilt with the settings that
#'   pipeline actually used (`marker_key = "chrom_pos"`, `parser = "vcfR"`,
#'   `ridge = 1e-6`, `ridge_order = "ridge_first"`, and the tuning values
#'   recorded in the old key), so that [build_partials()] finds it when called
#'   with those settings.
#' * `"optimizer"` -- `T3Predictathon2026/.../optimizer/cache/`: dosage
#'   matrices, their stats, the unparseable list and project accession lists.
#'   Dosages are renamed into the `"id"` marker scheme, which is how the
#'   optimizer named its markers, so they are never served to a `"chrom_pos"`
#'   request. Its stats gain the source size their dosage was parsed from.
#'
#' The pipeline's `combined_G.rds` and `genotypes.rds` are deliberately left
#' alone: they are the reference results a migrated run is checked against.
#' Anything the tool does not recognize is left alone and listed.
#'
#' @param from The cache directory to read (`data/` or `cache/`).
#' @param db_name The database those files came from, e.g. `"T3/Oat"`.
#' @param layout `"pipeline"` or `"optimizer"`.
#' @param cache_root Shared cache root; `NULL` uses [geno_cache_root()].
#' @param dry_run Only report what would be done. The default.
#' @param mode `"hardlink"`, `"copy"` or `"move"` (see Details).
#' @return A tibble, one row per file: `action`, `from`, `to`, `bytes`,
#'   `status`. When not a dry run it is also saved as a ledger under
#'   `<root>/v1/_migration/`.
#' @export
migrate_cache <- function(from, db_name, layout = c("pipeline", "optimizer"),
                          cache_root = NULL, dry_run = TRUE,
                          mode = c("hardlink", "copy", "move")) {
  layout <- match.arg(layout)
  mode   <- match.arg(mode)
  if (!dir.exists(from)) stop("no such directory: ", from, call. = FALSE)
  from <- normalizePath(from)
  cfg  <- geno_config(db_name, cache_root = cache_root, progress = FALSE)
  plan <- switch(layout,
                 pipeline  = .plan_pipeline(from, cfg),
                 optimizer = .plan_optimizer(from, cfg))
  if (!nrow(plan)) {
    message("nothing to migrate under ", from)
    return(plan)
  }
  plan$status <- ifelse(file.exists(plan$to), "already-present",
                        ifelse(plan$action == "report", "left-alone", "planned"))
  if (dry_run) {
    .report_plan(plan, dry_run = TRUE)
    return(plan)
  }
  todo <- which(plan$status == "planned")
  for (i in todo) plan$status[i] <- .apply_step(plan[i, ], mode)
  .report_plan(plan, dry_run = FALSE)
  dir.create(.migration_dir(cfg), showWarnings = FALSE, recursive = TRUE)
  ledger <- file.path(.migration_dir(cfg),
                      sprintf("ledger_%s_%s.rds", cfg$db_slug,
                              format(Sys.time(), "%Y%m%d-%H%M%S")))
  saveRDS(plan, ledger)
  message("ledger: ", ledger)
  invisible(plan)
}

.step <- function(action, from, to, payload = list()) {
  tibble::tibble(action = action, from = from, to = to,
                 bytes = ifelse(is.na(from), NA_real_, file.size(from)),
                 payload = list(payload))
}

.empty_plan <- function() {
  tibble::tibble(action = character(), from = character(), to = character(),
                 bytes = numeric(), payload = list())
}

.plan_pipeline <- function(from, cfg) {
  steps <- list()
  vdir <- file.path(from, "vcf_cache")
  for (f in list.files(vdir, pattern = "^proto[^_]+_proj[^.]+\\.vcf(\\.gz)?$",
                       full.names = TRUE)) {
    steps[[length(steps) + 1]] <- .step("link", f,
                                        file.path(geno_cache_dir(cfg, "vcf"), basename(f)))
  }
  # The pipeline's own settings, recorded here once. Its tuning values come from
  # each old key; these are the ones it never recorded because it had no choice.
  pcfg <- cfg
  pcfg$marker_key <- "chrom_pos"; pcfg$parser <- "vcfR"
  pcfg$ridge <- 1e-6; pcfg$ridge_order <- "ridge_first"
  pdir <- file.path(from, "partials")
  for (kf in list.files(pdir, pattern = "^proto[^.]+\\.key\\.rds$", full.names = TRUE)) {
    payload <- sub("\\.key\\.rds$", ".rds", kf)
    if (!file.exists(payload)) next
    old <- readRDS(kf)
    c2 <- pcfg
    c2$panel_min <- old$panel_min; c2$max_missing <- old$max_missing
    c2$min_maf <- old$min_maf; c2$impute <- old$impute
    c2$target_density <- old$density %||% 0; c2$seed <- old$seed
    key <- .protocol_key_parts(c2, old$protocol, old$files, old$relevant,
                               old$n_all_samples, old$aliases)
    dest <- .keyed_path(geno_cache_dir(cfg, "partials"), paste0("proto", old$protocol), key)
    steps[[length(steps) + 1]] <- .step("copy_keyed", payload, dest, list(key = key))
  }
  ped <- file.path(pdir, "pedigree.rds")
  if (file.exists(ped) && file.exists(.key_file(ped)) && length(readRDS(ped))) {
    old <- readRDS(.key_file(ped))
    key <- .pedigree_key(cfg, old$groups, old$keep, basename(old$ped_dir))
    dest <- .keyed_path(geno_cache_dir(cfg, "partials"), "pedigree", key)
    steps[[length(steps) + 1]] <- .step("copy_keyed", ped, dest, list(key = key))
  }
  for (f in file.path(from, c("combined_G.rds", "genotypes.rds"))) {
    if (file.exists(f)) steps[[length(steps) + 1]] <- .step("report", f, NA_character_)
  }
  if (!length(steps)) return(.empty_plan())
  dplyr::bind_rows(steps)
}

.plan_optimizer <- function(from, cfg) {
  steps <- list()
  # Both the nested layout and the pre-migration flat one.
  find <- function(sub, pattern) {
    unique(c(list.files(file.path(from, sub), pattern = pattern, full.names = TRUE),
             list.files(from, pattern = pattern, full.names = TRUE)))
  }
  dos <- find("dosage", "^dosage_[^_]+(_thin[0-9]+)?_sz[0-9]+\\.rds$")
  dosage_sz <- list()
  for (f in dos) {
    nm  <- basename(f)
    pid <- sub("^dosage_([^_]+)_.*$", "\\1", nm)
    new <- sub(paste0("^dosage_", pid, "_"), paste0("dosage_", pid, "_id_"), nm)
    steps[[length(steps) + 1]] <- .step("link", f, file.path(geno_cache_dir(cfg, "dosage"), new))
    d <- .parse_dosage_name(f)
    if (is.null(dosage_sz[[pid]]) || d$thin < dosage_sz[[pid]]$thin) dosage_sz[[pid]] <- d
  }
  for (f in find("stat", "^stat_[^.]+\\.rds$")) {
    pid <- sub("^stat_(.*)\\.rds$", "\\1", basename(f))
    st  <- readRDS(f)
    if (!is.null(dosage_sz[[pid]])) st$source_size <- dosage_sz[[pid]]$sz
    steps[[length(steps) + 1]] <- .step("write", f,
                                        file.path(geno_cache_dir(cfg, "stat"), basename(f)),
                                        list(value = st))
  }
  for (f in find("unparseable", "^unparseable_[^.]+\\.rds$")) {
    steps[[length(steps) + 1]] <- .step("link", f,
                                        file.path(geno_cache_dir(cfg, "unparseable"), basename(f)))
  }
  for (f in find("proj_acc", "^proj_acc_[^.]+\\.rds$")) {
    steps[[length(steps) + 1]] <- .step("link", f,
                                        file.path(geno_cache_dir(cfg, "proj_acc"), basename(f)))
  }
  # A cache root nested inside the cache root is a symptom, not a layout: say so
  # rather than guessing which copy is current.
  nested <- file.path(from, "cache")
  if (dir.exists(nested)) steps[[length(steps) + 1]] <- .step("report", nested, NA_character_)
  if (!length(steps)) return(.empty_plan())
  dplyr::bind_rows(steps)
}

.apply_step <- function(step, mode) {
  dir.create(dirname(step$to), showWarnings = FALSE, recursive = TRUE)
  ok <- tryCatch(switch(step$action,
    link = .transfer(step$from, step$to, mode),
    copy_keyed = {
      # Copy regardless of mode: see the note at the top of this file.
      m <- if (mode == "move") "move" else "copy"
      .transfer(step$from, step$to, m) &&
        { .atomic_save(step$payload[[1]]$key, .key_file(step$to)); TRUE }
    },
    write = { .atomic_save(step$payload[[1]]$value, step$to); TRUE },
    FALSE), error = function(e) {
      warning("migration step failed for ", step$from, ": ", conditionMessage(e),
              call. = FALSE)
      FALSE
    })
  if (isTRUE(ok)) paste0("done (", step$action, ")") else "failed"
}

.transfer <- function(from, to, mode) {
  ok <- switch(mode,
    hardlink = suppressWarnings(file.link(from, to)),
    copy     = file.copy(from, to, copy.date = TRUE),
    move     = file.rename(from, to))
  if (!isTRUE(ok) && mode == "hardlink") {
    # Different volume: a hard link is impossible, fall back to a verified copy.
    ok <- file.copy(from, to, copy.date = TRUE)
  }
  isTRUE(ok) && file.exists(to) && file.size(to) == file.size(if (mode == "move") to else from)
}

.report_plan <- function(plan, dry_run) {
  tab <- table(plan$action, plan$status)
  message(if (dry_run) "Migration plan (dry run):" else "Migration result:")
  message(paste(utils::capture.output(print(tab)), collapse = "\n"))
  moved <- plan$status %in% c("planned", "done (link)", "done (copy_keyed)")
  message(sprintf("  %s of data %s", .fmt_bytes(sum(plan$bytes[moved], na.rm = TRUE)),
                  if (dry_run) "would be brought over" else "brought over"))
  left <- plan$from[plan$action == "report"]
  if (length(left)) {
    message("  left alone, look at these yourself:\n",
            paste0("    ", left, collapse = "\n"))
  }
  invisible(NULL)
}
