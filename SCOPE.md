# Scope: T3Cache, T3BrapiHelpers and T3GenoTools

Three packages serve the T3 analysis repositories. This note says which one a
piece of code belongs in, so that they stay consistent. A copy of the rule lives
in each package's `CLAUDE.md`; keep them in step.

## The boundary

> **T3Cache** knows where things are kept and how an entry is keyed, locked and
> written. It knows nothing about BrAPI, genotypes or phenotypes.
>
> **T3BrapiHelpers** asks the server a question about **metadata** and returns a
> tidy answer: trials, germplasm, traits, locations, synonyms.
>
> **T3GenoTools** turns **genotype data into relationship matrices**, and
> remembers the expensive intermediate results.

Three rules settle almost every case:

1. **If it is a cache mechanism, it belongs in T3Cache; if it is a cached
   *answer*, it belongs with whoever asks the question.** T3BrapiHelpers is no
   longer stateless: it owns the `germplasm/` tier, because the whole-database
   germplasm table is a metadata answer and every repository needs it. What it
   must not own is the machinery -- keys, hashes, locks, roots.
2. **If it does numerical modelling, it belongs in T3GenoTools.** No linear
   algebra, EM, imputation or GRM arithmetic in T3BrapiHelpers.
3. **One door per thing.** One place talks to `/brapi/v1/germplasm`
   (`T3BrapiHelpers::t3_germplasm_table()`); one place resolves a database to a
   cache partition (`T3Cache::t3_db_slug()`); one place decides where the cache
   root is (`T3Cache::t3_cache_root()`).

| T3Cache | T3BrapiHelpers | T3GenoTools |
|---|---|---|
| the cache root and its database partitions | endpoint wrappers returning data frames | VCF download, validation, thinning, parsing |
| request keys, key diffs, `stable_hash()` | trials, traits, locations | dosage matrices, marker QC, imputation |
| atomic writes, TTLs, cross-process locks | the whole-database `germplasm/` tier | GRMs, EM combine, degrees of freedom |
| no BrAPI, no T3 dependency at all | synonyms: `t3_alias_lookup()`, `canonicalize_to_primary()` | coverage ranking of protocols / projects |
| | no numerical modelling, no RNG | pedigree partials (the `BrAPI_pedigree_relmat` contract) |

## Dependency direction

T3Cache depends on nothing but base R: it is the floor, and a dependency there is
a dependency for every repository on the machine. T3BrapiHelpers and T3GenoTools
both `Imports:` it. T3GenoTools `Imports:` T3BrapiHelpers -- for the germplasm
table and the synonym functions, and only for them. T3BrapiHelpers lists
T3GenoTools in `Suggests:` only; an `Imports:` edge back would be a cycle.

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

## The cache is written only through T3Cache

No repository should write into the cache root (still
`tools::R_user_dir("T3GenoTools", "data")`, because that is where the existing
entries are) except through `T3Cache`'s functions, directly or through one of the
two packages above it. Its file names are hashes of requests made with
`stable_hash()`, and its layout is versioned (`v1/`); code that writes there
directly will produce entries nothing can find, or worse, finds wrongly.

A repository keeps only results it computed itself. There is no `synonyms/` tier
any more: it was a request-keyed subset of `germplasm/`, and keeping both is how
two callers' synonym maps came to disagree about the same accession.
