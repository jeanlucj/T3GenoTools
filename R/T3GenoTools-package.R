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
#'   the wheat, barley and oat instances. Its primitives are \pkg{T3Cache}'s, so
#'   that \pkg{T3BrapiHelpers} writes its germplasm tier into the same cache
#'   under the same rules.
#'
#' @section Scope: \pkg{T3Cache} holds the cache machinery and knows nothing
#'   about BrAPI. \pkg{T3BrapiHelpers} answers questions about metadata,
#'   including the whole-database germplasm table. This package turns genotype
#'   data into relationship matrices. See `SCOPE.md` in the source repository.
#'
#' @keywords internal
#' @importFrom rlang %||%
"_PACKAGE"
