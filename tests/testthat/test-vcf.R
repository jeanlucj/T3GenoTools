parsers <- c("stream", "vcfR")

for (parser in parsers) {
  test_that(paste0("[", parser, "] vcf_to_dosage round-trips genotypes, NA included"), {
    if (parser == "vcfR") skip_if_not_installed("vcfR")
    D <- make_dosage(6, 8); D[1, 1] <- NA
    vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
    M <- vcf_to_dosage(vcf, target_density = NULL, parser = parser)
    expect_equal(dim(M), c(6, 8))
    expect_false(anyDuplicated(colnames(M)) > 0)
    expect_equal(colnames(M), paste0("1_", seq_len(8) * 100))   # CHROM_POS
    expect_equal(unname(M[rownames(D), ]), unname(D), ignore_attr = TRUE)
    expect_true(is.na(M["L1", 1]))
    expect_equal(attr(M, "marker_key"), "chrom_pos")
  })

  test_that(paste0("[", parser, "] vcf_to_dosage restricts to keep_samples"), {
    if (parser == "vcfR") skip_if_not_installed("vcfR")
    vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), make_dosage(6, 5))
    M <- vcf_to_dosage(vcf, keep_samples = c("L2", "L4"), target_density = NULL,
                       parser = parser)
    expect_setequal(rownames(M), c("L2", "L4"))
    expect_null(vcf_to_dosage(vcf, keep_samples = "nobody", parser = parser))
  })

  test_that(paste0("[", parser, "] synonyms are matched and relabelled"), {
    if (parser == "vcfR") skip_if_not_installed("vcfR")
    D <- make_dosage(4, 5); rownames(D)[2] <- "PRELIM_9"
    vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
    lk <- c(PRELIM_9 = "FINAL_9", FINAL_9 = "FINAL_9")
    M <- vcf_to_dosage(vcf, keep_samples = "FINAL_9", target_density = NULL,
                       alias_lookup = lk, parser = parser)
    expect_equal(rownames(M), "FINAL_9")
    expect_null(names(rownames(M)))                 # no stray names on the dimnames
    expect_equal(unname(M["FINAL_9", ]), unname(D["PRELIM_9", ]), ignore_attr = TRUE)
  })

  test_that(paste0("[", parser, "] thinning keeps about target_density markers"), {
    if (parser == "vcfR") skip_if_not_installed("vcfR")
    vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), make_dosage(4, 100))
    M <- vcf_to_dosage(vcf, target_density = 25, parser = parser)
    expect_equal(ncol(M), 25)                        # every 4th of 100
    expect_equal(colnames(M)[1:2], c("1_100", "1_500"))
    expect_equal(ncol(vcf_to_dosage(vcf, target_density = 60, parser = parser)), 100)
    expect_equal(ncol(vcf_to_dosage(vcf, thin = 10, parser = parser)), 10)
  })

  test_that(paste0("[", parser, "] marker_key = 'id' keeps the ID column"), {
    if (parser == "vcfR") skip_if_not_installed("vcfR")
    D <- make_dosage(3, 3)
    vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D,
                          ids = c("snpA", "snpB", "snpA"))
    M <- vcf_to_dosage(vcf, marker_key = "id", target_density = NULL, parser = parser)
    expect_equal(colnames(M), c("snpA", "snpB", "snpA.1"))
    expect_equal(attr(M, "marker_key"), "id")
  })
}

test_that("the two parsers agree", {
  skip_if_not_installed("vcfR")
  D <- make_dosage(15, 60, seed = 4); D[sample(length(D), 40)] <- NA
  vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D,
                        chrom = c("chr1A", "2B"))
  for (td in list(NULL, 20)) {
    a <- vcf_to_dosage(vcf, target_density = td, parser = "stream")
    b <- vcf_to_dosage(vcf, target_density = td, parser = "vcfR")
    expect_equal(a, b, ignore_attr = "dimnames")     # integer vs double storage aside
    expect_identical(dimnames(a), dimnames(b))
  }
})

test_that("CHROM loses a leading 'chr', case-insensitively", {
  D <- make_dosage(2, 3)
  vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D,
                        chrom = c("chr1A", "CHR1A", "1A"), pos = c(5, 6, 7))
  expect_equal(colnames(vcf_to_dosage(vcf, target_density = NULL)),
               c("1A_5", "1A_6", "1A_7"))
})

test_that("the same physical markers merge into ONE marker set", {
  # Two projects genotype the same five positions; one fills ID with SNP names,
  # the other with ".". Keyed by ID they look like ten markers, every accession is
  # half missing, and QC throws the accessions away -- the failure that made the
  # pipeline switch to CHROM_POS. Keyed by position they are five.
  a <- make_dosage(4, 5, seed = 1, prefix = "A")
  b <- make_dosage(4, 5, seed = 2, prefix = "B")
  va <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), a,
                       ids = paste0("snp", 1:5))
  vb <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), b)
  cp <- merge_dosage(list(vcf_to_dosage(va, target_density = NULL),
                          vcf_to_dosage(vb, target_density = NULL)))
  expect_equal(dim(cp), c(8, 5))
  expect_false(anyNA(cp))
  id <- merge_dosage(list(vcf_to_dosage(va, target_density = NULL, marker_key = "id"),
                          vcf_to_dosage(vb, target_density = NULL, marker_key = "id")))
  expect_gt(ncol(id), 5)                             # the pathology, reproduced
})

test_that("merge_dosage refuses to mix marker naming schemes", {
  D <- make_dosage(3, 3)
  vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
  expect_error(merge_dosage(list(vcf_to_dosage(vcf, target_density = NULL),
                                 vcf_to_dosage(vcf, target_density = NULL,
                                               marker_key = "id"))),
               "marker_key")
})

test_that("merge_dosage unions markers and keeps the first copy of an accession", {
  a <- make_dosage(3, 3, seed = 1, prefix = "X"); colnames(a) <- c("m1", "m2", "m3")
  b <- make_dosage(3, 3, seed = 2, prefix = "Y"); colnames(b) <- c("m3", "m4", "m5")
  M <- merge_dosage(list(a, b))
  expect_setequal(colnames(M), paste0("m", 1:5))
  expect_equal(nrow(M), 6)
  expect_true(is.na(M["X1", "m4"]))
  rownames(b)[1] <- "X1"
  expect_equal(M2 <- merge_dosage(list(a, b))["X1", "m1"], a["X1", "m1"])
})

test_that("vcf_stat and read_vcf_samples read the header; count_markers counts", {
  D <- make_dosage(3, 7)
  vcf <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
  expect_equal(read_vcf_samples(vcf), c("L1", "L2", "L3"))
  st <- vcf_stat(vcf)
  expect_equal(st[c("n_samples", "n_markers")], list(n_samples = 3L, n_markers = 7L))
  expect_equal(count_markers(vcf), 7)
})

test_that("a transposed or non-VCF file is rejected", {
  bad <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c("#CHROM\t1A\t1A\t1B", "POS\t10\t20\t30"), bad)
  expect_error(vcf_stat(bad), "not a standard VCF")
  html <- withr::local_tempfile(fileext = ".vcf")
  writeLines("<html>500</html>", html)
  expect_error(vcf_stat(html), "no #CHROM")
  expect_false(T3GenoTools:::.vcf_complete(html))
})

test_that(".vcf_complete needs a sample and a data line", {
  f <- withr::local_tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"), f)
  expect_false(T3GenoTools:::.vcf_complete(f))       # header only
  write_test_vcf(f, make_dosage(2, 2))
  expect_true(T3GenoTools:::.vcf_complete(f))
})

test_that("the stream parser reads gzip content whatever the extension", {
  D <- make_dosage(3, 4)
  plain <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
  gz <- withr::local_tempfile(fileext = ".vcf")         # gzip bytes, .vcf name
  con <- gzfile(gz, "w"); writeLines(readLines(plain), con); close(con)
  expect_equal(vcf_to_dosage(gz, target_density = NULL),
               vcf_to_dosage(plain, target_density = NULL))
})

test_that("a ragged line is skipped, not fatal, in the stream parser", {
  D <- make_dosage(3, 4)
  f <- write_test_vcf(withr::local_tempfile(fileext = ".vcf"), D)
  lines <- readLines(f)
  writeLines(c(lines, "1\t999\t.\tA"), f)
  expect_equal(ncol(vcf_to_dosage(f, target_density = NULL)), 4)
})
