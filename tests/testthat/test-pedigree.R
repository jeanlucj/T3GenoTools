ped_csv <- function(dir, name, i, j, r) {
  csv <- file.path(dir, name)
  readr::write_csv(tibble::tibble(germplasmDbId_i = i, germplasmDbId_j = j,
                                  relationship = r), csv)
  csv
}

test_that("read_pedigree_group rebuilds a dense symmetric matrix", {
  csv <- ped_csv(withr::local_tempdir(), "g.csv", c(101, 102, 101), c(101, 102, 102),
                 c(1, 1, 0.5))
  A <- read_pedigree_group(csv)
  expect_equal(dim(A), c(2, 2))
  expect_true(isSymmetric(unname(A)))
  expect_equal(A["101", "102"], 0.5)
})

test_that("read_pedigree_group densifies only the kept pairs", {
  csv <- ped_csv(withr::local_tempdir(), "g.csv", c(101, 102, 103, 101, 102),
                 c(101, 102, 103, 102, 103), c(1, 1, 1, 0.5, 0.25))
  A <- read_pedigree_group(csv, keep_dbids = c("101", "102"))
  expect_setequal(rownames(A), c("101", "102"))
})

test_that("pedigree ids survive as written (no 1e+06)", {
  csv <- ped_csv(withr::local_tempdir(), "g.csv", c(1000000, 1000000), c(1000000, 2),
                 c(1, 0.5))
  expect_true("1000000" %in% rownames(read_pedigree_group(csv)))
})

test_that("pedigree_partials standardizes and restricts to keep_names", {
  dir <- file.path(withr::local_tempdir(), "T3_Oat"); dir.create(dir)
  csv <- ped_csv(dir, "T3_Oat_group2.csv", c(101, 102, 103), c(101, 102, 103), c(1, 1, 1))
  members <- stats::setNames(list(c("101", "102", "103")), csv)
  d2n <- stats::setNames(c("LineA", "LineB", "Bridge"), c("101", "102", "103"))
  hit <- suppressMessages(pedigree_partials(members, d2n, c("LineA", "LineB", "Bridge")))
  expect_length(hit, 1)
  expect_equal(mean(diag(hit[[1]])), 1)
  expect_setequal(rownames(hit[[1]]), c("LineA", "LineB", "Bridge"))
  sub <- suppressMessages(pedigree_partials(members, d2n, c("LineA", "LineB")))
  expect_setequal(rownames(sub[[1]]), c("LineA", "LineB"))
  expect_length(suppressMessages(pedigree_partials(members, d2n, "Z")), 0)
  expect_length(suppressMessages(pedigree_partials(list(), d2n, "LineA")), 0)
})

test_that("germplasm_name_map reads the companion cache", {
  parent <- withr::local_tempdir()
  dir <- file.path(parent, "T3_Oat"); dir.create(dir)
  saveRDS(list(list(germplasmDbId = 7, germplasmName = "LineG"),
               list(germplasmDbId = 8, germplasmName = "LineH")),
          file.path(parent, "germplasm_cache_T3_Oat.rds"))
  expect_equal(germplasm_name_map(dir)[c("7", "8")], c(`7` = "LineG", `8` = "LineH"))
  expect_message(expect_length(germplasm_name_map(file.path(parent, "Absent")), 0))
  expect_length(germplasm_name_map(NULL), 0)
})

test_that("resolve_names_to_dbids maps names and reports misses", {
  parent <- withr::local_tempdir()
  dir <- file.path(parent, "T3_Oat"); dir.create(dir)
  saveRDS(list(list(germplasmDbId = 7, germplasmName = "LineG")),
          file.path(parent, "germplasm_cache_T3_Oat.rds"))
  expect_message(res <- resolve_names_to_dbids(c("LineG", "Ghost"), dir),
                 "could not be resolved")
  expect_equal(res$germplasmDbId, "7")
  expect_equal(nrow(resolve_names_to_dbids(character(), dir)), 0)
})

test_that("pedigree_group_members prefers the groups rds, falls back to the CSV", {
  parent <- withr::local_tempdir()
  dir <- file.path(parent, "T3_Oat"); dir.create(dir)
  csv <- ped_csv(dir, "T3_Oat_group1.csv", c(7, 8), c(7, 8), c(1, 1))
  rds <- file.path(dir, "T3_Oat_pedigree_groups.rds")
  saveRDS(list(group1 = c("7", "8", "9")), rds)
  expect_setequal(pedigree_group_members(dir)[[csv]], c("7", "8", "9"))
  file.remove(rds)
  expect_setequal(pedigree_group_members(dir)[[csv]], c("7", "8"))
  expect_length(pedigree_group_members(NULL), 0)
})

test_that("a malformed companion fails loudly", {
  bad <- ped_csv(withr::local_tempdir(), "g.csv", "1", "1", 1)
  readr::write_csv(tibble::tibble(germplasmDbId_i = "1", relationship = 1), bad)
  expect_error(read_pedigree_group(bad), "missing column")

  parent <- withr::local_tempdir()
  dir <- file.path(parent, "T3_Oat"); dir.create(dir)
  saveRDS(data.frame(germplasmDbId = 1, germplasmName = "X"),
          file.path(parent, "germplasm_cache_T3_Oat.rds"))
  expect_error(germplasm_name_map(dir), "germplasm records")

  dirp <- file.path(withr::local_tempdir(), "T3_Oat"); dir.create(dirp)
  saveRDS(list(c("1", "2"), "3"), file.path(dirp, "T3_Oat_pedigree_groups.rds"))
  expect_error(pedigree_group_members(dirp), "named list")
})
