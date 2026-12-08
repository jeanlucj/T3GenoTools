#' Configure a genotyping run
#'
#' Every function in the package takes one of these instead of reading global
#' variables. It carries two different kinds of thing, and the difference
#' matters:
#'
#' * **Identity** -- `db_name`. It decides which partition of the shared cache a
#'   result lives in (see [geno_cache_dir()]). Breedbase DbIds are *not* unique
#'   across T3 instances -- wheat, barley and oat each have a genotyping
#'   protocol 47 -- so a result must never be looked up without it.
#' * **Tuning** -- everything else. These are what go into cache keys.
#'
#' @param db_name Name of the database the connection points at, e.g.
#'   `"T3/Oat"`, `"T3/Barley"`, `"T3/Wheat"` (the names used by
#'   `BrAPI::getBrAPIConnection()`). Required: there is no safe default. Any
#'   known spelling is accepted and folded to the canonical one by
#'   [T3Cache::t3_db_name()], so two repositories cannot end up with two
#'   partitions of one database.
#' @param cache_root Root of the shared cache. `NULL` resolves it with
#'   [geno_cache_root()].
#' @param target_density Thin a VCF to about this many markers before parsing.
#'   `NULL` or `0` disables thinning.
#' @param max_missing Drop markers, then accessions, with more than this
#'   fraction of missing calls.
#' @param min_maf Drop markers with a minor-allele frequency below this.
#' @param impute How to fill the remaining missing calls: `"mean"` (marker
#'   mean) or `"glmnet"` (per-marker elastic net on the most correlated
#'   markers; needs the \pkg{glmnet} package).
#' @param panel_min Estimate each protocol's GRM on at least this many
#'   accessions, filling up with accessions nobody asked about, then subset
#'   back. Allele frequencies and imputation estimated on a handful of
#'   accessions are unstable. `0` disables the fill.
#' @param grm_df_mean,grm_df_stdev Centre and maximum spread of the EM degrees
#'   of freedom given to marker GRMs (see [center_dfs()]).
#' @param pedigree_df Fixed EM degrees of freedom for pedigree partials.
#' @param marker_key How a marker is named: `"chrom_pos"` (canonical
#'   `CHROM_POS`, leading `chr` stripped) or `"id"` (the VCF `ID` column). See
#'   [vcf_to_dosage()] for why `"chrom_pos"` is the default.
#' @param parser `"vcfR"` or `"stream"` -- see [vcf_to_dosage()].
#' @param ridge Ridge added to a GRM's diagonal.
#' @param ridge_order `"ridge_first"` adds `ridge` to the raw VanRaden matrix
#'   and then standardizes it; `"standardize_first"` standardizes first, then
#'   adds `max(ridge, 1e-6)`, so the ridge is exact relative to a unit diagonal.
#'   See [finalize_grm()].
#' @param em_control An [covcomb_control()] object.
#' @param use_synonyms Relabel VCF sample names that are synonyms of a
#'   requested accession to its primary name (needs a connection with a
#'   `$search` method).
#' @param seed Seed for the panel filler draw. Each protocol is seeded
#'   independently, and the caller's random-number stream is never touched.
#' @param coverage_max_age_days How long a coverage table or an archived-file
#'   list may be reused. The server's answer changes when genotyping is added.
#' @param germplasm_max_age_days How long the shared whole-database germplasm
#'   table (the `germplasm/` tier, written by
#'   `T3BrapiHelpers::t3_germplasm_table()`) may be reused before it is pulled
#'   again. Accessions are added far more often than they are renamed, and T3
#'   does not populate BrAPI's `lastUpdate`, so there is nothing to validate it
#'   against -- only a TTL and an explicit refresh.
#' @param dosage_budget_bytes Largest dense dosage matrix [get_dosage()] will
#'   cache; bigger projects are cached thinned.
#' @param download_tries Attempts per VCF download.
#' @param retry_failed_after_days A download that failed is not attempted again
#'   for this many days. Some archives (multi-GB GBS panels) fail every time, and
#'   each attempt can wait out BrAPI.R's one-hour timeout. `refresh = TRUE`
#'   ignores the memory; so does deleting its file under `failed/`.
#' @param progress Narrate progress. Defaults to `interactive()`.
#'
#' @return An object of class `geno_config`.
#' @examples
#' cfg <- geno_config("T3/Oat", impute = "mean")
#' cfg
#' @export
geno_config <- function(db_name,
                        cache_root = NULL,
                        target_density = 10000,
                        max_missing = 0.5,
                        min_maf = 0.01,
                        impute = c("mean", "glmnet"),
                        panel_min = 1000,
                        grm_df_mean = 60,
                        grm_df_stdev = 15,
                        pedigree_df = 30,
                        marker_key = c("chrom_pos", "id"),
                        parser = c("stream", "vcfR"),
                        ridge = 1e-6,
                        ridge_order = c("standardize_first", "ridge_first"),
                        em_control = covcomb_control(),
                        use_synonyms = TRUE,
                        seed = 2345,
                        coverage_max_age_days = 7,
                        germplasm_max_age_days = 30,
                        dosage_budget_bytes = 2e9,
                        download_tries = 2,
                        retry_failed_after_days = 7,
                        progress = interactive()) {
  if (missing(db_name) || !is.character(db_name) || length(db_name) != 1 ||
      is.na(db_name) || !nzchar(db_name)) {
    stop("geno_config() needs `db_name`, e.g. \"T3/Oat\". It partitions the ",
         "shared cache: the same DbId means different things on different ",
         "T3 instances.", call. = FALSE)
  }
  impute      <- match.arg(impute)
  marker_key  <- match.arg(marker_key)
  parser      <- match.arg(parser)
  ridge_order <- match.arg(ridge_order)
  if (!inherits(em_control, "covcomb_control")) {
    stop("`em_control` must come from covcomb_control().", call. = FALSE)
  }
  if (parser == "vcfR" && !requireNamespace("vcfR", quietly = TRUE)) {
    stop("parser = \"vcfR\" needs the vcfR package.", call. = FALSE)
  }
  if (impute == "glmnet" && !requireNamespace("glmnet", quietly = TRUE)) {
    stop("impute = \"glmnet\" needs the glmnet package.", call. = FALSE)
  }
  num <- function(x, nm, lo = 0, hi = Inf) {
    if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lo || x > hi) {
      stop("`", nm, "` must be a single number in [", lo, ", ", hi, "].",
           call. = FALSE)
    }
    # Cache keys hash these values, and stable_hash(1000L) != stable_hash(1000):
    # store every tuning number as a double so an integer literal does not
    # masquerade as a different request.
    as.numeric(x)
  }
  # Canonicalize before storing it: db_name goes into every cache key, so two
  # spellings of one database would otherwise be two different requests for the
  # same thing -- the partition would be shared and the keys would not.
  db_name <- T3Cache::t3_db_name(db_name)
  structure(list(
    db_name        = db_name,
    db_slug        = db_slug(db_name),
    cache_root     = cache_root,
    target_density = if (is.null(target_density)) 0 else num(target_density, "target_density"),
    max_missing    = num(max_missing, "max_missing", 0, 1),
    min_maf        = num(min_maf, "min_maf", 0, 0.5),
    impute         = impute,
    panel_min      = num(panel_min, "panel_min"),
    grm_df_mean    = num(grm_df_mean, "grm_df_mean", 1e-8),
    grm_df_stdev   = num(grm_df_stdev, "grm_df_stdev"),
    pedigree_df    = num(pedigree_df, "pedigree_df", 1e-8),
    marker_key     = marker_key,
    parser         = parser,
    ridge          = num(ridge, "ridge"),
    ridge_order    = ridge_order,
    em_control     = em_control,
    use_synonyms   = isTRUE(use_synonyms),
    seed           = num(seed, "seed", -Inf),
    coverage_max_age_days = num(coverage_max_age_days, "coverage_max_age_days"),
    germplasm_max_age_days = num(germplasm_max_age_days, "germplasm_max_age_days"),
    dosage_budget_bytes   = num(dosage_budget_bytes, "dosage_budget_bytes", 1),
    download_tries = max(1L, as.integer(download_tries)),
    retry_failed_after_days = num(retry_failed_after_days, "retry_failed_after_days"),
    progress       = isTRUE(progress)
  ), class = "geno_config")
}

#' @export
print.geno_config <- function(x, ...) {
  cat("<geno_config> ", x$db_name, "  (cache partition '", x$db_slug, "')\n",
      sep = "")
  cat("  cache root : ", geno_cache_root(x$cache_root), "\n", sep = "")
  show <- setdiff(names(x), c("db_name", "db_slug", "cache_root", "em_control"))
  for (nm in show) {
    cat(sprintf("  %-22s %s\n", nm, format(x[[nm]])))
  }
  cat("  em_control : ", format(x$em_control), "\n", sep = "")
  invisible(x)
}

.check_cfg <- function(cfg) {
  if (!inherits(cfg, "geno_config")) {
    stop("`cfg` must come from geno_config().", call. = FALSE)
  }
  invisible(cfg)
}
