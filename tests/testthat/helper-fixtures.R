# Shared fixtures. testthat sources helper*.R before running the tests.

# Every test that touches the cache gets its own throwaway root, so the suite can
# never read or write the real shared cache.
local_cache <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  withr::local_options(T3Cache.cache_root = root, T3GenoTools.cache_root = NULL,
                       .local_envir = env)
  withr::local_envvar(T3_CACHE = "", T3GENOTOOLS_CACHE = "", .local_envir = env)
  root
}

test_cfg <- function(db_name = "T3/Test", ...) {
  geno_config(db_name, impute = "mean", progress = FALSE, ...)
}

# A minimal VCF from a dosage matrix (accessions x markers, 0/1/2/NA).
# By default every ID is "." -- the case that makes naming markers by ID unsafe.
write_test_vcf <- function(path, dosage, chrom = "1", pos = NULL, ids = NULL) {
  gt_of <- c("0" = "0/0", "1" = "0/1", "2" = "1/1")
  pos <- pos %||% (seq_len(ncol(dosage)) * 100L)
  ids <- ids %||% rep(".", ncol(dosage))
  chrom <- rep_len(chrom, ncol(dosage))
  hdr <- c("##fileformat=VCFv4.2",
           "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
           paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", rownames(dosage)), collapse = "\t"))
  body <- vapply(seq_len(ncol(dosage)), function(j) {
    calls <- ifelse(is.na(dosage[, j]), "./.", gt_of[as.character(dosage[, j])])
    paste(c(chrom[j], pos[j], ids[j], "A", "G", ".", "PASS", ".", "GT", calls),
          collapse = "\t")
  }, character(1))
  writeLines(c(hdr, body), path)
  path
}

make_dosage <- function(n_acc = 20, n_mar = 50, seed = 1, prefix = "L") {
  withr::with_seed(seed, {
    M <- matrix(sample(0:2, n_acc * n_mar, replace = TRUE), n_acc, n_mar)
  })
  dimnames(M) <- list(paste0(prefix, seq_len(n_acc)), paste0("m", seq_len(n_mar)))
  M
}

# A fake Breedbase connection: two protocols (501, 502), each with one project
# (101, 102), overlapping on accessions N5..N7 and the bridges B1, B2.
# `calls` counts downloads, so tests can prove a cache was used.
fake_conn <- function(dosages = NULL, fail_download = FALSE) {
  if (is.null(dosages)) {
    p1 <- make_dosage(9, 40, seed = 11, prefix = "")
    rownames(p1) <- c(paste0("N", 1:7), "B1", "B2")
    p2 <- make_dosage(8, 40, seed = 12, prefix = "")
    rownames(p2) <- c(paste0("N", 5:10), "B1", "B2")
    dosages <- list(`101` = p1, `102` = p2)
  }
  calls <- new.env(); calls$download <- 0L; calls$coverage <- 0L
  proto_of <- c(`101` = "501", `102` = "502")
  arch_row <- function(proj) {
    data.frame(protocol_id = proto_of[[proj]], protocol_name = "P",
               project_id = proj, project_name = paste0("proj", proj),
               file_name = paste0("f", proj, ".vcf"), stringsAsFactors = FALSE)
  }
  cov_content <- function(type) {
    n <- sprintf
    list(results = list(
      counts = stats::setNames(
        list(list("501", "502"), stats::setNames(list(7L, 6L), c("501", "502")), 10L),
        c(n("ranked_genotyping_%ss", type), n("accessions_by_genotyping_%s", type),
          "accessions_total")),
      lookups = stats::setNames(list(stats::setNames(list("ProtoA", "ProtoB"),
                                                     c("501", "502"))),
                                n("genotyping_%ss", type))))
  }
  list(
    calls = calls,
    filter_geno_protocols = function(accessions) {
      calls$coverage <- calls$coverage + 1L
      list(content = cov_content("protocol"))
    },
    filter_geno_projects = function(accessions) list(content = cov_content("project")),
    vcf_archived_list = function(genotyping_protocol_id = NULL, genotyping_project_id = NULL) {
      if (!is.null(genotyping_project_id)) return(arch_row(as.character(genotyping_project_id)))
      arch_row(if (as.character(genotyping_protocol_id) == "501") "101" else "102")
    },
    vcf_archived = function(output, genotyping_protocol_id = NULL,
                            genotyping_project_id, file_name = NULL) {
      calls$download <- calls$download + 1L
      if (fail_download) {
        # What BrAPI.R really does on an HTTP error: warn, and write the error page.
        writeLines("<html><body>500 Internal Server Error</body></html>", output)
        return(invisible(NULL))
      }
      write_test_vcf(output, dosages[[as.character(genotyping_project_id)]])
    })
}

# A connection that answers GET /germplasm the way a Breedbase does, so the
# shared germplasm tier can be exercised offline. `calls$germplasm` counts
# requests, so a test can prove the whole-database pull happened once.
fake_germ_conn <- function(records = NULL, base = fake_conn()) {
  if (is.null(records)) {
    records <- list(
      list(germplasmDbId = "5", germplasmName = "N5",
           synonyms = list("PRELIM_N5")),
      list(germplasmDbId = "6", germplasmName = "N6", synonyms = list()),
      list(germplasmDbId = "99", germplasmName = "SOMEONE_ELSE",
           synonyms = list("PRELIM_X")))
  }
  base$calls$germplasm <- 0L
  base$search <- function(call, body = list(), ...) {
    stop("the whole-database germplasm table should have answered this")
  }
  base$get <- function(call, query = list(), ...) {
    if (!identical(call, "germplasm")) stop("unexpected call: ", call)
    base$calls$germplasm <- base$calls$germplasm + 1L
    list(metadata = list(pagination = list(currentPage = 0L, pageSize = 1000L,
                                           totalCount = length(records),
                                           totalPages = 1L)),
         data = records)
  }
  base
}

fake_accessions <- function(n = 10) {
  tibble::tibble(germplasmDbId = as.character(seq_len(n)),
                 germplasmName = paste0("N", seq_len(n)))
}

# Count VCF parses: the expensive work the partial cache exists to skip.
count_parses <- function(env = parent.frame()) {
  hits <- new.env(); hits$n <- 0L
  orig <- T3GenoTools::vcf_to_dosage
  testthat::local_mocked_bindings(
    vcf_to_dosage = function(...) { hits$n <- hits$n + 1L; orig(...) },
    .package = "T3GenoTools", .env = env)
  function() hits$n
}
