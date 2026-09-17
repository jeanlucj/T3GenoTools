#' T3GenoTools: genotype dosages, relationship matrices and a shared cache for T3
#'
#' Given the accessions of a study, find the genotyping protocols on a T3
#' Breedbase instance that cover them, turn their archived VCFs into dosage
#' matrices, build a relationship matrix per protocol, and combine them -- with
#' pedigree matrices if available -- into one, with a Wishart-EM combiner.
#'
#' Start with [geno_config()] and [build_grm()].
#'
#' @section The shared cache: every expensive intermediate is kept in one
#'   per-user cache ([geno_cache_root()]) that all projects on the machine share,
#'   partitioned by database ([db_slug()]) because Breedbase DbIds repeat across
#'   the wheat, barley and oat instances.
#'
#' @section Scope: `T3BrapiHelpers` answers questions about metadata and keeps
#'   no state. This package turns genotype data into relationship matrices and
#'   owns the cache. See `SCOPE.md` in the source repository.
#'
#' @keywords internal
#' @importFrom rlang %||%
"_PACKAGE"
