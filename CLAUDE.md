# CLAUDE.md

Guidance for Claude Code working in this repository.

## What this is

An R package: genotyping-source discovery, VCF -> dosage, per-protocol GRMs, and a
Wishart-EM combine, over one **shared, species-aware cache** used by every sibling
repository. Usage is in `README.md`; the scope boundary with T3BrapiHelpers is
`SCOPE.md`; how results compare with the code this replaced is
`dev/EQUIVALENCE.md`. Keep those current when behaviour changes.

## Commands

`T3Cache` is a sibling repository (`../T3Cache`) and is **not on GitHub yet**, so
nothing in `Remotes:` can resolve it. Install it first, and after any change to
it:

```sh
R CMD INSTALL ../T3Cache
```

Add `github::jeanlucj/T3Cache` to `Remotes:` here and in `../T3BrapiHelpers` once
that repository is pushed -- until then CI cannot build either package.

```r
devtools::document()   # after any roxygen change; NAMESPACE is generated
devtools::test()       # offline; fake connections, throwaway cache roots
devtools::check(args = "--no-manual")   # must stay 0 errors / 0 warnings / 0 notes
```

Beware: a plain `devtools::install()` here resolves `Remotes:` and will
**overwrite a locally modified `T3BrapiHelpers`** with GitHub's released version.
Use `R CMD INSTALL .` while both are being changed together.

## Conventions

- snake_case, roxygen2 with markdown, `pkg::fn()` for everything not imported,
  `%||%` from rlang. Never `library()`, never `here::here()`, never `set.seed()`
  (use `withr::with_seed()` -- the caller's random stream is not ours).
- A connection is always an argument; the package never creates one.
- Narration goes through `.note()` / `.note_cache()` (gated by `cfg$progress`);
  a rebuild reason goes through `.note_rebuild()` and is **never** gated -- it has
  to survive a batch run. All are classed `t3geno_progress` messages so consumers
  can re-route them.
- Tests must never touch the real cache: every test that caches calls
  `local_cache()`.

## Scope boundary with T3Cache and T3BrapiHelpers

Cache *machinery* -- roots, partitions, keys, hashes, locks -- belongs in
`../T3Cache`, which depends on nothing but base R and knows nothing about BrAPI.
Metadata questions with tidy answers belong in `../T3BrapiHelpers`, including the
whole-database `germplasm/` tier it now writes. Numerical modelling belongs here.
This package Imports both (T3BrapiHelpers for the germplasm table and synonyms
only); T3BrapiHelpers only *Suggests* this one, for its deprecated
`covariance_combiner()` shim -- an Imports edge back is a cycle. Full note:
`SCOPE.md`.

## Things that need several files to understand

- **Three cache-key styles, on purpose** (`R/cache.R` header). VCFs are named as
  the server names them. Dosages keep a filename-encoded `(project, marker key,
  thin, size)` key because marker density is negotiable -- do not fold them into
  `keyed_read()`. Everything else is request-keyed: hash-named file + `.key.rds`
  sidecar, hash-named because the cache is shared and two requests for the same
  protocol must not overwrite each other.
- **The cache primitives are T3Cache's.** `R/cache.R` is now the adapter: the
  tier layout, the negative cache, and the binding of each call to a
  `geno_config()`. `cache_key()`, `stable_hash()`, `file_stamp()` and
  `keyed_write()` are re-exported unchanged, so callers did not have to move;
  `keyed_read()` is a wrapper that wires in this package's narration.
- **Hashes must survive R upgrades.** Use `stable_hash()`, never `rlang::hash()`
  or anything built on `serialize()`: serialization format 3 embeds the R version,
  and identical partials hashed differently under R 4.5.2 and 4.6.1. A change to
  it renames every cache entry -- every repository's, not just this one's -- and
  its output is pinned by a test in T3Cache.
- **`db_name` is in every key and `db_slug` in every path.** DbIds repeat across
  T3 instances. `geno_config()` canonicalizes `db_name` through
  `T3Cache::t3_db_name()`, so two spellings of one database cannot share a
  partition while disagreeing about its keys.
- **Synonyms come from the shared germplasm table.** `build_alias_lookup()` reads
  `T3BrapiHelpers::t3_alias_lookup()` over the whole-database `germplasm/` tier
  and caches nothing itself. The old `synonyms/` tier is gone: a request-keyed
  synonym map is why fixing the lookup fixed nothing already cached.
- **The expensive/cheap split** (`build_partials()` / `combine_partials()`). The
  combine is cached on the partials' hashes and the *derived* df vector, and
  deliberately **not** on the accession set: subsetting and injecting ungenotyped
  training lines happen after it, uncached, so a changed target set reuses it.
- **Partial keys use `relevant`**, the requested accessions the protocol actually
  carries, not the whole request -- otherwise every protocol rebuilds whenever
  anyone adds an accession. Keys are assembled only in `.protocol_key_parts()`;
  `migrate_cache()` uses it too, which is what makes a migrated partial a hit.
- **Filler panels are seeded per protocol** (`.protocol_seed()`). The pipeline
  seeded once, so a cached protocol shifted every later protocol's draw.
- **The EM combiner reproduces both historical copies exactly.** `eps = 0,
  loglik_eps = 0` is T3BrapiHelpers' old implementation; the defaults are
  BrAPI_pipeline_for_selection's. `combine_covariances()` keeps the old 1-based
  `match()` indexing internally (the phantom row it creates is inert) precisely
  so the arithmetic -- and the results -- stay identical; do not "clean it up".
  Both equivalences are tested against frozen oracles.
- **BrAPI.R hazards** (see `R/discovery.R`): `vcf_archived()` prompts with
  `readline()` when more than one file matches -- an infinite loop in batch -- so
  always pass protocol, project **and** file name; and it only *warns* on an HTTP
  error while writing the error page into the output file, so a download is
  accepted only if `.vcf_complete()` says it is a VCF.
- **Migration hard-links** (no extra disk, source untouched), except pipeline
  partials, which are copied: the pipeline rewrites them in place, which would
  write through a hard link into the shared cache.
