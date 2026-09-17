# How T3GenoTools' results compare with the code it replaced

Written 2026-09-16 when the package was extracted. Each claim says how it was
checked. "Identical" means `identical()`, not a tolerance.

## Tier A -- the EM combiner (tested in CI, `test-grm-covcomb.R`)

| reference | package call | result |
|---|---|---|
| `T3BrapiHelpers::covariance_combiner()` 0.9.2 | `covariance_combiner(..., eps = 0, loglik_eps = 0)` | **identical** `psi` and `loglik_path` |
| `BrAPI_pipeline_for_selection/code/em_covariance_combiner.R` (frozen in `tests/testthat/fixtures/`) | `covariance_combiner(...)` defaults | **identical** `psi` and `loglik_path` |
| the pipeline's `.em_combine()` | `combine_covariances()` | **identical** named `G` |
| the T3BrapiHelpers 0.9.3 shim | vs the installed 0.9.2 | **identical** `psi`, `sampling_cov`, `loglik_path` (checked by hand in a scratch library) |

The two historical implementations differ **only** through the E-step ridge
(`eps`); `loglik_eps` never touches the estimate (tested). This confirms the
optimizer's `dev/EM_COMBINE_COMPARISON.md` item 2, which measured them 1.23e-3
apart, and locates the whole difference.

The list-based M-step (T3BrapiHelpers) and the incremental one (pipeline, and now
the package) sum the same terms in the same order, so they agree to the bit; the
package keeps only the incremental one, which never holds all the expectation
matrices at once.

## Tier B -- the oat pipeline's real data (checked by hand, 2026-09-16)

Data: `BrAPI_pipeline_for_selection/data/`, built 2026-09-11 under R 4.5.2 --
10 marker protocols (66 47 70 8 69 51 46 54 65 9) plus 2 pedigree partials,
3607 accessions in the combine, 824 in the final `G`.

**B1 -- combine the stored partials.** `combine_covariances()` on the pipeline's
own stored partials, in its protocol order, with its degrees of freedom:
**`identical()` to `data/combined_G.rds`, max difference 0**, under R 4.5.2 with
the Accelerate BLAS the pipeline ran on (7.4 min). The partials' `stable_hash()`
values are the same under R 4.5.2 and R 4.6.1.

**B2 -- the whole request, live.** `build_grm()` against the live T3/Oat server
with the pipeline's settings (`impute = "glmnet"`, `parser = "vcfR"`,
`ridge_order = "ridge_first"`, its config values), its training/test accessions,
and the migrated cache:

- every partial -- 10 protocols and the pedigree partial -- was a **cache hit**:
  the live synonym map (1525 aliases), coverage, VCF stamps and relevant-accession
  sets all rebuilt the migrated keys exactly;
- `protocol_ids` and `markers`: **identical**;
- `G`: same 824 names; max difference **5.2e-12**; the full combined matrix
  1.7e-11. This run was under R 4.6.1 with R's reference BLAS; B1 shows the
  difference is the BLAS, not the code.

The live request found an **11th** covering protocol, 61 ("GBS Diversity 2024",
71 accessions), which the pipeline also saw but could not download (its config
says multi-GB GBS panels are skipped). B2 was therefore run on the 10 protocols the
pipeline actually used. That archive is why download failures are now remembered
for `retry_failed_after_days` (default 7): each attempt can wait out BrAPI.R's
one-hour timeout.

### Performance note: the BLAS

The same combine took **2.3 hours** under R 4.6.1 and **7.4 minutes** under R
4.5.2. R 4.5 had been pointed at Apple's Accelerate BLAS
(`libRblas.dylib -> libRblas.vecLib.dylib`); the fresh R 4.6 install uses R's
reference BLAS (a 2000 x 2000 `crossprod()` takes 4.46 s vs 0.03 s). Peak memory
of the combine was 2.8 GB. Results from the two BLAS libraries agree to ~1e-11,
and the cache key does not record the BLAS, so a cached combine may come from
either.

## Deliberate differences from BrAPI_pipeline_for_selection

Reproduce the pipeline with `geno_config(marker_key = "chrom_pos", parser = "vcfR",
ridge = 1e-6, ridge_order = "ridge_first", impute = "glmnet")` and its other
config values. What still differs, and why:

1. **Filler panels are seeded per protocol.** The pipeline called `set.seed(SEED)`
   once and drew each protocol's filler accessions in turn. A protocol served from
   cache skipped its draw, so every later protocol's panel depended on what
   happened to be cached, and a rebuilt partial could not reproduce the cached
   one. The package seeds each draw from `(seed, protocol id)`
   (`.protocol_seed()`) and never touches the caller's random stream. A partial
   *rebuilt* by the package therefore has different filler accessions from the
   pipeline's, and so slightly different imputation and GRM. Partials *migrated*
   from the pipeline are used as they are: the filler draw is a nuisance, the
   pipeline's own key never recorded it either, and rebuilding would cost hours.
2. **Synonym names no longer leak into dimnames.**
   `T3BrapiHelpers::canonicalize_to_primary()` returns a named vector, and R keeps
   those names on matrix dimnames. The package drops them. Values are unaffected.
3. **Downloads are validated.** The pipeline accepted any non-empty file; BrAPI.R
   only *warns* on an HTTP error and writes the error page into the output file,
   which the pipeline would then have kept as a VCF forever. The package keeps a
   download only if it has a `#CHROM` header, a sample and a data line.
4. **The pedigree key uses the directory's name, not its absolute path**, so
   moving a checkout no longer invalidates it.
5. **Coverage and archived-file lists are cached** (7 days by default). The
   pipeline asked the server every run.

## Deliberate differences from the T3Predictathon2026 optimizer

1. **Marker naming.** The optimizer named markers by the VCF `ID` column; the
   package defaults to canonical `CHROM_POS`, because `ID` is populated
   inconsistently across T3 projects and a merge keyed on it doubles the marker
   set. Its migrated dosages are kept in the `"id"` scheme and served only to
   `marker_key = "id"` requests; `merge_dosage()` refuses to mix schemes.
2. **Synonym canonicalization** of VCF sample names, which the optimizer detected
   but did not do (its `docs/LESSONS.md` #6 says otherwise).
3. **Imputation and panel floor** follow the pipeline (`glmnet` available,
   `panel_min`), and **pedigree partials** are supported, closing the optimizer's
   block-diagonal degeneracy for disjoint panels (its LESSONS #13).
4. **Degrees of freedom**: effective-n re-centred, as the optimizer had already
   adopted.
5. **E-step regularization** (`eps = 1e-5`) by default; the optimizer relied on a
   pre-combine ridge and T3BrapiHelpers' unregularized combiner. This changes
   every `em_combine` score, so the optimizer should switch at a store boundary.
6. **`_sz` is now checked.** The optimizer wrote the source VCF size into the
   dosage file name and never read it back.
7. **Lock staleness** is judged by pid liveness and a heartbeat, not by the lock
   directory's age.

## Cache hashes

The package names cache entries with `stable_hash()`, not `rlang::hash()`.
Identical partials hashed alike under R 4.5.2 / rlang 1.2.0 and differently
under R 4.6.1 / rlang 1.3.0 -- serialization format 3 embeds the R version -- so
a serialize-based name would orphan the whole shared cache at every R upgrade.
`stable_hash()` gives the same value under both (checked on the 12 oat partials
and a golden object, which the test suite pins).
