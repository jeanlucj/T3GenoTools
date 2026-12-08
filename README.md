# T3GenoTools

Given the accessions of a study, find the genotyping protocols on a
[T3](https://triticeaetoolbox.org) Breedbase instance that cover them, turn their
archived VCFs into dosage matrices, build a relationship matrix per protocol, and
combine them -- with pedigree matrices where available -- into one, using a
Wishart-EM covariance combiner.

Every expensive intermediate is kept in **one per-user cache shared by every
project**, partitioned by database, because Breedbase DbIds repeat across the
wheat, barley and oat instances.

## Install

```r
remotes::install_github("jeanlucj/T3GenoTools")
```

It depends on [T3BrapiHelpers](https://github.com/jeanlucj/T3BrapiHelpers) and,
for real connections, [BrAPI.R](https://github.com/TriticeaeToolbox/BrAPI.R).
BrAPI.R calls `httr::timeout()` unqualified, so attach httr (`library(httr)`) in a
session that talks to a server. Optional: `vcfR` (`parser = "vcfR"`), `glmnet`
(`impute = "glmnet"`).

## Use

```r
library(httr)
conn <- BrAPI::getBrAPIConnection("T3/Barley")
conn$login(username = Sys.getenv("T3_USERNAME"), password = Sys.getenv("T3_PASSWORD"))

cfg <- T3GenoTools::geno_config("T3/Barley", impute = "glmnet")

# train: a tibble of (germplasmDbId, germplasmName)
g <- T3GenoTools::build_grm(conn, train, cfg = cfg)
g$G           # relationship matrix, by germplasmName
g$protocols   # which genotyping protocols covered the accessions
```

`build_grm()` is two steps, and they are exposed separately because one is
expensive and the other is not:

```r
parts <- build_partials(conn, train, cfg = cfg)     # download, parse, QC, impute: slow, cached
G1 <- combine_partials(parts, cfg)$G                 # EM combine: fast, cached
G2 <- combine_partials(parts, geno_config("T3/Barley", grm_df_mean = 120))$G
```

Other entry points: `get_dosage()` (a whole project's dosage matrix, cached at the
densest thinning your memory budget allows), `find_geno_sources()`,
`combine_covariances()` (EM-combine any named partial covariance matrices),
`vcf_to_dosage()`.

## The shared cache

```r
geno_cache_root()
#> ~/Library/Application Support/org.R-project.R/R/T3GenoTools   (macOS)
```

It is `tools::R_user_dir("T3GenoTools", "data")` -- the *data* directory, not the
*cache* directory, because macOS may purge `~/Library/Caches` and these files take
hours to rebuild. Override it with `options(T3Cache.cache_root = ...)`, the
environment variable `T3_CACHE`, or `geno_config(cache_root = ...)` -- for example
to put it on node-local scratch on a cluster. (`T3GENOTOOLS_CACHE` still works and
warns: the cache no longer holds only genotypes.)

**It is outside every git repository, so a backup of your repositories does not
include it.**

```
<root>/v1/<database>/          e.g. v1/T3_Oat, v1/T3_Barley, v1/T3_Wheat
  vcf/  dosage/  stat/  unparseable/  partials/  grm/  coverage/  archive/  proj_acc/  locks/
  germplasm/                   written by T3BrapiHelpers
```

The primitives -- the root and partition resolution, request keys, the stable
hash, atomic writes and the locks -- are
[T3Cache](https://github.com/jeanlucj/T3Cache)'s, which this package and
`T3BrapiHelpers` both import. That is what makes their caches *the same cache*: a
repository that wants a germplasm table does not have to depend on a genotype
package to get one, and the germplasm table it reads is the one used to match VCF
sample names here.

- **Species-aware.** The same protocol id on two databases is two entries. One
  database spelled two ways (`"T3/Oat"`, `"oat.triticeaetoolbox.org"`) is one
  partition: `T3Cache::t3_db_slug()` is the only lookup.
- **Request-keyed.** Entries are named by a hash of the request, with the request
  itself in a sidecar `.key.rds`. When a request misses, the package prints which
  setting differs from the closest earlier one, so a slow rebuild says why.
- **Upgrade-proof.** The hashes (`stable_hash()`) are computed from the data's
  bytes, not from `serialize()`, which embeds the R version and would rename every
  entry at each R upgrade.
- **Shared safely.** Writes are atomic; concurrent processes -- from any
  repository -- coordinate with locks whose holders are checked for liveness.
- **Density-negotiable dosages.** A dosage cached at every *e*-th marker serves
  any coarser request without a download.

### Bringing an existing project cache in

```r
migrate_cache("../BrAPI_pipeline_for_selection/data", "T3/Oat", "pipeline")          # dry run
migrate_cache("../BrAPI_pipeline_for_selection/data", "T3/Oat", "pipeline", dry_run = FALSE)
```

Files are hard-linked, so nothing is duplicated and the source repository keeps
working untouched; a ledger of every step is written under `v1/_migration/`.

## Where this came from

It consolidates code that existed, and had drifted, in three places:
`BrAPI_pipeline_for_selection` (`code/04_find_genotyping.R`, `grm_utils.R`),
`T3Predictathon2026`'s optimizer (`R/genotypes.R`, `data_access.R`, `pipeline.R`),
and `T3BrapiHelpers::covariance_combiner()`. What changed, and how results compare
with each origin, is in [`dev/EQUIVALENCE.md`](dev/EQUIVALENCE.md). What belongs
here rather than in T3BrapiHelpers is in [`SCOPE.md`](SCOPE.md).
