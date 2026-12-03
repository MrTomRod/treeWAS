> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `asr(type = "ML")`: hard states of tied posteriors depend on the RNG state

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

Discrete maximum-likelihood ancestral state reconstruction in `asr(type = "ML", method = "discrete")` calls `phangorn::ancestral.pml(fit, type = "ml", return = "phyDat")`. For non-DNA data, `phangorn` turns the posterior matrix into hard states using `max.col(tmp)`, whose default `ties.method = "random"` breaks exact (and within-`1e-5`-relative-tolerance) ties using R's RNG. Because `treeWAS()` reconstructs the phenotype *before* applying `set.seed(seed)`, a symmetric tie (for example at the root of `((a,b),(c,d))` with tips `0, 0, 1, 1`) makes `asr(type = "ML")` — and therefore `treeWAS(..., phen.reconstruction = "ML", seed = 1)` — depend on whatever RNG state the session happened to be in beforehand.

The underlying phangorn tie-breaking behaviour has been raised with phangorn's maintainer as a question in https://github.com/KlausVigo/phangorn/pull/191. This commit makes `asr()` deterministic on treeWAS's own side without requiring any change in phangorn.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `ML`, `reconstruction`, `seed`, `reproducible`.

* #83 (closed): "Identical simultaneous/subsequent scores across all simulated sites while using the ML method" — a different cause.

No existing report of RNG-dependent ML tie-breaking.

## Reproducer

[`reproducers/05-ml-ties-deterministic.R`](reproducers/05-ml-ties-deterministic.R) (needs only `ape`, `phangorn`, and `treeWAS`). Runs `asr(type = "ML", method = "discrete")` on `((a:1,b:1):1,(c:1,d:1):1);` with tips `0, 0, 1, 1` (root posterior `0.5 / 0.5`) after `set.seed(1)` through `set.seed(8)`.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

tree <- read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
phen <- c(a = 0, b = 0, c = 1, d = 1)

## 1. Discrete ML ancestral reconstruction of a tied root (posterior is 0.5 / 0.5)
rec <- function() suppressMessages(asr(var = phen, tree = tree, type = "ML", method = "discrete"))
cat("\nroot state of the phenotype, set.seed(1..8) before asr(type = 'ML'):\n")
print(sapply(1:8, function(s) { set.seed(s); r <- rec(); unname(r[length(r) - 2]) }))

cat("\nfull reconstruction (tips a-d, then internal nodes) for set.seed(1) and set.seed(4):\n")
set.seed(1); print(rec())
set.seed(4); print(rec())

## 2. RNG consumption check
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(rec()); u2 <- runif(1)
cat("\nrunif(1) after set.seed(1): without asr() =", round(u1, 6), "| after asr() =", round(u2, 6), "\n")
```

Output on `master` (`f44fe94`, CRAN phangorn 2.12.1):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

root state of the phenotype, set.seed(1..8) before asr(type = 'ML'):
[1] 1 1 1 0 1 0 0 1

full reconstruction (tips a-d, then internal nodes) for set.seed(1) and set.seed(4):
a b c d 5 6 7 
0 0 1 1 1 0 1 
a b c d 5 6 7 
0 0 1 1 0 0 1 

runif(1) after set.seed(1): without asr() = 0.265509 | after asr() = 0.372124 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`fc31c962`](https://github.com/MrTomRod/treeWAS/commit/fc31c96289da6d829f68b5ddd5cd7f9e045753b6), CRAN phangorn 2.12.1):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

root state of the phenotype, set.seed(1..8) before asr(type = 'ML'):
[1] 0 0 0 0 0 0 0 0

full reconstruction (tips a-d, then internal nodes) for set.seed(1) and set.seed(4):
a b c d 5 6 7 
0 0 1 1 0 0 1 
a b c d 5 6 7 
0 0 1 1 0 0 1 

runif(1) after set.seed(1): without asr() = 0.265509 | after asr() = 0.372124 
```

Running the same script against phangorn development `main` (3.0.0.1) produced identical output before and after.

Note on `.Random.seed`: `phangorn::ancestral.pml()` computes `max.col()` internally before checking `return == "prob"`, so calling `ancestral.pml(return = "prob")` still advances `.Random.seed` on a tie even though the random tie-break result is discarded. The returned hard states from `asr()` are completely deterministic across RNG states, and `treeWAS(..., seed = ...)` resets `set.seed(seed)` before `snp.sim()`.

## Root cause

* [R/reconstruct.R#L262](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L262), [L310](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L310), and [L524](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L524): all three discrete ML paths call `phangorn::ancestral.pml(fit, type = "ml", return = "phyDat")`.
* [R/treeWAS.R#L1333](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1333): `phen.rec <- asr(...)` runs before `treeWAS()` applies `seed` in `snp.sim()`.

## Fix

Commit [`fc31c96289da6d829f68b5ddd5cd7f9e045753b6`](https://github.com/MrTomRod/treeWAS/commit/fc31c96289da6d829f68b5ddd5cd7f9e045753b6) ("asr: deterministic tie-breaking in discrete ML reconstruction").

Replace the three `phangorn::ancestral.pml(fit, type = "ml", return = "phyDat")` calls with an internal helper `.ml.hard.states(fit)` that requests `return = "prob"` and picks the first maximum using `.first.max()` with `max.col()`'s relative tolerance (`1e-5 * max(abs(row))`), returning the same `phyDat` object structure (`rbind(data, res)`).

Judgement call: picking the first state among tied maxima is arbitrary (as opposed to leaving tied nodes fractional), chosen for determinism while preserving the hard-state `phyDat` return type expected by the rest of `asr()`.

## Verification

Measured in R 4.5.2 (ape 5.8.1) with both CRAN phangorn 2.12.1 and phangorn `main` (3.0.0.1):

* **100 random datasets (4–20 tips, 2-state and 3-state discrete characters, 15 loci each):**
  * CRAN phangorn 2.12.1: 100/100 had no ties within `1e-5`; `.ml.hard.states(fit)` was `identical()` to `ancestral.pml(fit, type = "ml", return = "phyDat")` in **100 / 100** cases, and `asr(type = "ML")` on the PR branch was `identical()` to `master` in **100 / 100** cases and identical across seeds in **100 / 100** cases.
  * phangorn `main` (3.0.0.1): 100/100 had no ties; `.ml.hard.states(fit)` was `identical()` to `ancestral.pml(fit, type = "ml", return = "phyDat")` in **100 / 100** cases and deterministic across seeds in **100 / 100** cases.
* **Exact-tie reproducer above:** root state across `set.seed(1..8)` changed from `1 1 1 0 1 0 0 1` (`master`) to `0 0 0 0 0 0 0 0` (PR branch) on both phangorn 2.12.1 and phangorn `main` (3.0.0.1).

## Impact

Measured with the script above: on the symmetric 4-tip tree, the ML root state flips between `0` and `1` depending on the pre-call RNG state on `master`, and is deterministically `0` on the PR branch. Exact ties occur mainly in symmetric trees or subtrees; on 100 random asymmetric trees no ties occurred and results were unchanged in 100 of 100 cases.
