# Scope: T3GenoTools and T3BrapiHelpers

Two packages serve the T3 analysis repositories. This note says which one a piece
of code belongs in, so that they stay consistent. A copy of the rule lives in
both packages' `CLAUDE.md`; keep the three in step.

## The boundary

> **T3BrapiHelpers** asks the server a question about **metadata** and returns a
> tidy answer: trials, germplasm, traits, locations, synonyms.
>
> **T3GenoTools** turns **genotype data into relationship matrices**, and
> remembers the expensive intermediate results.

Two rules settle almost every case:

1. **If it writes to disk, it belongs in T3GenoTools.** T3BrapiHelpers is
   stateless. All caching lives here, in the one shared cache.
2. **If it does numerical modelling, it belongs in T3GenoTools.** No linear
   algebra, EM, imputation or GRM arithmetic in T3BrapiHelpers.

| T3BrapiHelpers | T3GenoTools |
|---|---|
| endpoint wrappers returning data frames | anything that reads or writes files |
| trials, germplasm, traits, locations | VCF download, validation, thinning, parsing |
| synonyms: `build_synonym_lookup()`, `canonicalize_to_primary()` | dosage matrices, marker QC, imputation |
| stateless; no RNG | GRMs, EM combine, degrees of freedom |
| | coverage ranking of genotyping protocols / projects |
| | pedigree partials (the `BrAPI_pedigree_relmat` contract) |
| | the shared, species-aware cache |

## Dependency direction

T3GenoTools `Imports:` T3BrapiHelpers -- for the synonym functions, and only
for them. If that stops being true, drop the dependency.

T3BrapiHelpers lists T3GenoTools in **`Suggests:` only**, for the deprecated
`covariance_combiner()` shim, which calls it through `requireNamespace()`. An
`Imports:` edge in that direction would be a cycle: neither package could be
installed. Both install orders were verified when the shim was added.

## Rulings on the ambiguous cases

- **`filter_geno_protocols()` / `filter_geno_projects()` wrappers.** By shape
  they are endpoint wrappers (T3BrapiHelpers); by use they only ever feed a
  relationship matrix. They live in T3GenoTools (`find_geno_sources()`), because
  they are Breedbase extensions rather than standard BrAPI and nothing else
  calls them. Revisit if a second consumer appears.
  (`T3BrapiHelpers::get_geno_protocol_from_germ_vec()`, which asks the search
  wizard per accession and returns a data frame, stays where it is: it is a
  metadata query.)
- **Synonyms** stay in T3BrapiHelpers: they are pure metadata.
- **The EM combiner** moved here in T3BrapiHelpers 0.9.3.
  `T3BrapiHelpers::covariance_combiner()` is a deprecated shim that forwards with
  `eps = 0, loglik_eps = 0`, reproducing the old results bit for bit, so that
  nothing that depended on it changes numerically without a commit saying so.
- **`save_archived_vcf()`**, an unfinished, unexported T3BrapiHelpers file that
  referred to an undefined global, was removed; downloading archived VCFs is
  `download_protocol_vcfs()`.

## The cache belongs to T3GenoTools alone

No other package or repository should write into
`tools::R_user_dir("T3GenoTools", "data")` except through this package's
functions. Its file names are hashes of requests made with `stable_hash()`, and
its layout is versioned (`v1/`); code that writes there directly will produce
entries this package cannot find, or worse, finds wrongly.
