# VCF reading, validation, thinning and conversion to dosage.
#
# Two parsers, one contract:
#   "vcfR"   -- vcfR::read.vcfR on a (possibly pre-thinned) copy of the file. The
#               parser BrAPI_pipeline_for_selection used; kept so its results can
#               be reproduced.
#   "stream" -- fixed-size chunks of readLines(), thinning inline. The parser the
#               optimizer used. Peak memory is one chunk plus the kept result
#               whatever the file size, it needs no temporary thinned copy, and it
#               skips a malformed line instead of failing a multi-GB archive.
# Both return an accessions x markers matrix coded 0/1/2 (count of the ALT
# allele), NA for anything else -- missing, multi-allelic, haploid.

.open_vcf <- function(path) {
  if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
}

#' Sample names from a VCF header
#'
#' Reads only up to the `#CHROM` line.
#'
#' @param path Path to a `.vcf` or `.vcf.gz`.
#' @return Character vector of sample names.
#' @export
read_vcf_samples <- function(path) {
  con <- .open_vcf(path)
  on.exit(close(con))
  repeat {
    line <- readLines(con, n = 1)
    if (!length(line)) stop("No #CHROM header found in ", basename(path), call. = FALSE)
    if (startsWith(line, "#CHROM")) return(strsplit(line, "\t")[[1]][-(1:9)])
  }
}

#' Count variant lines in a VCF
#'
#' Streams the file, so memory is bounded.
#'
#' @param path Path to a VCF.
#' @param block Lines read per chunk.
#' @return Integer count of non-header lines.
#' @export
count_markers <- function(path, block = 100000L) {
  con <- .open_vcf(path)
  on.exit(close(con))
  n <- 0L
  repeat {
    lines <- readLines(con, n = block)
    if (!length(lines)) break
    n <- n + sum(!startsWith(lines, "#"))
  }
  n
}

# Read up to the #CHROM line from an OPEN connection, validate the standard VCF
# column layout, and return the split header. Rejects a transposed / non-VCF
# export: some T3 archives store markers as columns, so the "#CHROM" row holds
# chromosome labels and the next row starts with POS. No VCF parser can read that.
.vcf_header <- function(con) {
  repeat {
    line <- readLines(con, 1L)
    if (!length(line)) stop("no #CHROM header line", call. = FALSE)
    if (startsWith(line, "#CHROM")) {
      h <- strsplit(line, "\t", fixed = TRUE)[[1]]
      if (length(h) < 10L || h[2] != "POS" ||
          !identical(h[c(3L, 4L, 5L, 9L)], c("ID", "REF", "ALT", "FORMAT"))) {
        stop("not a standard VCF header (transposed or malformed): first fields ",
             paste(utils::head(h, 4L), collapse = ","), call. = FALSE)
      }
      return(h)
    }
  }
}

#' Validate and measure a VCF
#'
#' One cheap streaming pass, no genotype parsing: sample names from the header,
#' variant count from the body. Errors on a file that is not a standard VCF.
#'
#' @param path Path to a VCF.
#' @return `list(samples, n_samples, n_markers)`.
#' @export
vcf_stat <- function(path) {
  con <- .open_vcf(path)
  on.exit(close(con), add = TRUE)
  header <- .vcf_header(con)
  n <- 0L
  repeat {
    ls <- readLines(con, 100000L)
    if (!length(ls)) break
    ls <- ls[!is.na(ls)]                  # a huge file can yield undecodable lines
    n <- n + sum(!startsWith(ls, "#"))
  }
  list(samples = header[-(1:9)], n_samples = length(header) - 9L, n_markers = n)
}

# A VCF is complete enough when it has a #CHROM header naming >= 1 sample AND at
# least one data line after it. Catches header-only, truncated and zero-sample
# downloads, which otherwise parse to an empty or tiny matrix.
.vcf_complete <- function(path) {
  con <- .open_vcf(path)
  on.exit(close(con))
  saw_chrom <- FALSE; n_samples <- 0L
  repeat {
    line <- tryCatch(readLines(con, 1), error = function(e) character())
    if (!length(line)) break
    if (!saw_chrom) {
      if (startsWith(line, "#CHROM")) {
        saw_chrom <- TRUE
        n_samples <- length(strsplit(line, "\t")[[1]]) - 9L
      }
      next
    }
    if (nzchar(line) && !startsWith(line, "#")) return(n_samples >= 1L)
  }
  FALSE
}

#' Thin a VCF to every n-th marker
#'
#' Streams `path` and writes every `n`-th variant line to `out`, keeping all
#' header lines.
#'
#' @param path Input VCF.
#' @param n Keep every `n`-th variant.
#' @param out Output path.
#' @param block Lines per chunk.
#' @return Number of variant lines written.
#' @export
thin_vcf <- function(path, n, out, block = 100000L) {
  con_in  <- .open_vcf(path)
  con_out <- file(out, "wt")
  on.exit({ close(con_in); close(con_out) })
  data_seen <- 0L; kept <- 0L
  repeat {
    lines <- readLines(con_in, n = block)
    if (!length(lines)) break
    is_hdr <- startsWith(lines, "#")
    global_data <- data_seen + cumsum(!is_hdr)          # 1-based data-line index
    keep <- is_hdr | (!is_hdr & ((global_data - 1L) %% n == 0L))
    writeLines(lines[keep], con_out)
    data_seen <- data_seen + sum(!is_hdr)
    kept <- kept + sum(keep & !is_hdr)
  }
  kept
}

# Every-k-th factor that brings n_markers down to about `target`. Thinning only
# engages at >= 2x the target, so a file just over it is read whole.
.thin_factor <- function(n_markers, target) {
  if (!.thinning_on(target)) return(1L)
  max(1L, as.integer(floor(n_markers / target)))
}

.thinning_on <- function(target) !is.null(target) && is.finite(target) && target > 0

# The thinning factor for `path`, counting its markers only when thinning is on.
.resolve_thin <- function(path, thin, target, counter) {
  if (!is.null(thin)) return(max(1L, as.integer(thin)))
  if (!.thinning_on(target)) return(1L)
  .thin_factor(counter(path), target)
}

#' Convert a VCF to a dosage matrix
#'
#' @section Marker names: With `marker_key = "chrom_pos"` a marker is named
#'   `CHROM_POS`, with a leading `chr` stripped from `CHROM`, and the VCF `ID`
#'   column is ignored. T3 projects populate `ID` inconsistently -- some with SNP
#'   names, some with `"."` -- and keying on it made the same physical marker look
#'   like two, which doubled the marker count of a cross-project merge, left
#'   every accession about half missing, and gutted the accession set in QC.
#'   `marker_key = "id"` keeps the `ID` column, for data cached before the switch.
#'   Names are made unique once, over the whole kept marker set.
#'
#' @section Synonyms: `alias_lookup` (from [build_alias_lookup()]) relabels a VCF
#'   sample that is a synonym of a requested accession to the primary name,
#'   *before* it is matched against `keep_samples` and before the rows are
#'   named, so a project carrying an accession under a preliminary name still
#'   matches.
#'
#' @param path Path to a `.vcf` or `.vcf.gz`.
#' @param keep_samples Primary accession names to keep; `NULL` keeps all.
#' @param target_density Thin to about this many markers. Ignored when `thin` is
#'   given.
#' @param thin Keep every `thin`-th marker. `NULL` derives it from
#'   `target_density`.
#' @param alias_lookup Named character vector, alias -> primary name.
#' @param marker_key `"chrom_pos"` or `"id"`.
#' @param parser `"stream"` or `"vcfR"`.
#' @return An accessions x markers matrix, or `NULL` if none of `keep_samples`
#'   is present or the file has no usable genotypes. The `"marker_key"`
#'   attribute records how markers are named.
#' @export
vcf_to_dosage <- function(path, keep_samples = NULL, target_density = 10000,
                          thin = NULL, alias_lookup = character(0),
                          marker_key = c("chrom_pos", "id"),
                          parser = c("stream", "vcfR")) {
  marker_key <- match.arg(marker_key)
  parser     <- match.arg(parser)
  M <- switch(parser,
    stream = .dosage_stream(path, keep_samples, target_density, thin,
                            alias_lookup, marker_key),
    vcfR   = .dosage_vcfr(path, keep_samples, target_density, thin,
                          alias_lookup, marker_key))
  if (!is.null(M)) attr(M, "marker_key") <- marker_key
  M
}

.canonical <- function(ids, alias_lookup) {
  unname(T3BrapiHelpers::canonicalize_to_primary(ids, alias_lookup))
}

.dosage_vcfr <- function(path, keep_samples, target_density, thin,
                         alias_lookup, marker_key) {
  if (!requireNamespace("vcfR", quietly = TRUE)) {
    stop("parser = \"vcfR\" needs the vcfR package.", call. = FALSE)
  }
  n <- .resolve_thin(path, thin, target_density, count_markers)
  read_path <- path
  if (n > 1L) {
    read_path <- tempfile(fileext = ".vcf")
    on.exit(unlink(read_path), add = TRUE)
    thin_vcf(path, n, read_path)
  }

  cols <- NULL
  if (!is.null(keep_samples)) {
    samples   <- read_vcf_samples(path)       # the header survives thinning unchanged
    canon     <- .canonical(samples, alias_lookup)
    keep_cols <- 9 + which(canon %in% keep_samples)
    if (!length(keep_cols)) return(NULL)
    cols <- c(1:9, keep_cols)
  }
  vcf <- if (is.null(cols)) vcfR::read.vcfR(read_path, verbose = FALSE)
         else               vcfR::read.vcfR(read_path, cols = cols, verbose = FALSE)
  if (is.null(vcf@gt) || ncol(vcf@gt) < 2) return(NULL)

  ids <- if (marker_key == "chrom_pos") {
    paste(sub("^chr", "", vcf@fix[, "CHROM"], ignore.case = TRUE),
          vcf@fix[, "POS"], sep = "_")
  } else {
    vcf@fix[, "ID"]
  }
  vcf@fix[, "ID"] <- make.unique(ids)          # vcfR requires unique ids
  gt <- vcfR::extract.gt(vcf, element = "GT")  # markers x samples
  g <- matrix(NA_real_, nrow(gt), ncol(gt), dimnames = dimnames(gt))
  g[gt %in% c("0/0", "0|0")] <- 0
  g[gt %in% c("0/1", "1/0", "0|1", "1|0")] <- 1
  g[gt %in% c("1/1", "1|1")] <- 2
  M <- t(g)                                    # accessions x markers
  rownames(M) <- .canonical(rownames(M), alias_lookup)
  M
}

.dosage_stream <- function(path, keep_samples, target_density, thin,
                           alias_lookup, marker_key) {
  n <- .resolve_thin(path, thin, target_density, function(p) vcf_stat(p)$n_markers)

  con <- .open_vcf(path)
  on.exit(close(con), add = TRUE)
  header  <- .vcf_header(con)
  samples <- .canonical(header[-(1:9)], alias_lookup)
  keep_idx <- if (is.null(keep_samples)) seq_along(samples)
              else which(samples %in% keep_samples)
  if (!length(keep_idx)) return(NULL)
  scol   <- 9L + keep_idx
  nfield <- length(header)

  blocks <- list(); ids <- list(); seen <- 0L
  repeat {
    lines <- readLines(con, 20000L)
    if (!length(lines)) break
    lines <- lines[!is.na(lines)]                   # undecodable lines (huge files)
    lines <- lines[!startsWith(lines, "#")]
    if (!length(lines)) next
    parts <- strsplit(lines, "\t", fixed = TRUE)
    good  <- lengths(parts) == nfield               # skip malformed (ragged) lines
    gi    <- seen + cumsum(good)
    seen  <- seen + sum(good)
    keeprow <- if (n > 1L) good & ((gi - 1L) %% n == 0L) else good
    parts <- parts[keeprow]
    if (!length(parts)) next
    m <- do.call(rbind, parts)
    ids[[length(ids) + 1L]] <- if (marker_key == "chrom_pos") {
      paste(sub("^chr", "", m[, 1L], ignore.case = TRUE), m[, 2L], sep = "_")
    } else {
      m[, 3L]
    }
    g <- sub(":.*", "", m[, scol, drop = FALSE])    # GT is the first ':' subfield
    g <- gsub("|", "/", g, fixed = TRUE)            # phased -> unphased
    num <- matrix(NA_integer_, nrow(g), ncol(g))
    num[g == "0/0"] <- 0L
    num[g == "0/1" | g == "1/0"] <- 1L
    num[g == "1/1"] <- 2L
    blocks[[length(blocks) + 1L]] <- num            # markers(chunk) x samples
  }
  if (!length(blocks)) return(NULL)
  mat <- t(do.call(rbind, blocks))                  # samples x markers
  rownames(mat) <- samples[keep_idx]
  # make.unique over the WHOLE vector, after streaming: per chunk, the same
  # duplicate would be named differently depending on where a chunk boundary fell.
  colnames(mat) <- make.unique(unlist(ids, use.names = FALSE))
  mat
}
