> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `get.fitch.n.mts()` on non-binary trees depends on unseeded RNG state and underestimates substitution counts

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

`get.fitch.n.mts()` computes per-locus substitution counts via `phangorn::fitch(tree, x.phyDat, site = "site")`. When `tree` is not binary (contains polytomies), `phangorn::fitch()` resolves the tree internally with `ape::multi2di(tree)` (default `random = TRUE`) before scoring. The returned substitution counts therefore depend on R's RNG state (and advance it), and they score one *random* binary resolution — which can be strictly lower than the exact Fitch–Hartigan parsimony score of the multifurcating tree (for a 4-tip star tree with tips `0, 0, 1, 1`, the exact score is `2`, while the resolution `((a,b),(c,d))` scores `1`). Because `treeWAS()` computes `n.subs` via `get.fitch.n.mts()` before applying its `seed` argument, runs on non-binary trees are not reproducible even with `seed` fixed, and their null simulations are calibrated from underestimated substitution counts.

The underlying phangorn behaviour has been raised with phangorn's maintainer in https://github.com/KlausVigo/phangorn/pull/191 (as a question there, since random resolution in `fitch()` may be intended).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `fitch`, `polytomy`, `multifurcat`, `binary`, `non-binary`.

* #46 (closed): "Error in phangorn dependency - non-binary tree" — discusses passing non-binary trees to `treeWAS()`.

No report of `get.fitch.n.mts()` returning RNG-dependent counts on non-binary trees.

## Reproducer

[`reproducers/04-fitch-multifurcating.R`](reproducers/04-fitch-multifurcating.R) (needs only `ape`, `phangorn`, and `treeWAS`). Tests `get.fitch.n.mts()` on (1) a 4-tip star tree `(a,b,c,d)` with tips `0, 0, 1, 1` (exact score `2`) across seeds and checks whether `.Random.seed` advances, (2) a 30-tip tree with polytomies and 200 random binary loci against `phangorn::sankoff(..., site = "site")`, and (3) a 30-tip binary tree.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. Star tree (4 tips, 1 polytomy), single locus with tips 0, 0, 1, 1:
##    exact Fitch-Hartigan score of this tree is 2 (any binary resolution can score 1 or 2).
star <- read.tree(text = "(a:1,b:1,c:1,d:1);")
X.star <- matrix(c(0, 0, 1, 1), ncol = 1, dimnames = list(star$tip.label, "L1"))

cat("\nstar tree (0,0,1,1), exact score = 2:\n")
set.seed(123)
cat("  get.fitch.n.mts(), 8 calls after set.seed(123):",
    sapply(1:8, function(i) get.fitch.n.mts(X.star, star)), "\n")
cat("  get.fitch.n.mts() after set.seed(1), (2), (3): ",
    {set.seed(1); get.fitch.n.mts(X.star, star)},
    {set.seed(2); get.fitch.n.mts(X.star, star)},
    {set.seed(3); get.fitch.n.mts(X.star, star)}, "\n")
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(get.fitch.n.mts(X.star, star)); u2 <- runif(1)
cat("  runif(1) after set.seed(1): without call =", round(u1, 6), "| after call =", round(u2, 6), "\n")

## 2. Random 30-tip tree with polytomies, 200 random binary loci:
set.seed(42)
tr <- di2multi(rtree(30), tol = 0.3)
X <- matrix(rbinom(30 * 200, 1, 0.3), nrow = 30,
            dimnames = list(tr$tip.label, paste0("L", 1:200)))
d <- phyDat(X, type = "USER", levels = c(0, 1))
exact <- sankoff(tr, d, site = "site")[attr(d, "index")]
set.seed(1); c1 <- get.fitch.n.mts(X, tr)
set.seed(2); c2 <- get.fitch.n.mts(X, tr)
set.seed(3); c3 <- get.fitch.n.mts(X, tr)
cat("\n30-tip tree,", Nnode(tr), "internal nodes (is.binary:", is.binary(tr), "), 200 loci:\n")
cat("  loci differing from exact sankoff score (seeds 1, 2, 3):",
    sum(c1 != exact), sum(c2 != exact), sum(c3 != exact), "\n")
cat("  total substitution counts (exact =", sum(exact), "):       ",
    sum(c1), sum(c2), sum(c3), "\n")
cat("  calls identical across seeds 1..3:", identical(c1, c2) && identical(c2, c3), "\n")

## 3. Binary tree: unaffected
set.seed(7)
tb <- rtree(30)
Xb <- matrix(rbinom(30 * 200, 1, 0.3), nrow = 30,
             dimnames = list(tb$tip.label, paste0("L", 1:200)))
d.b <- phyDat(Xb, type = "USER", levels = c(0, 1))
cat("\nbinary 30-tip tree: get.fitch.n.mts == sankoff at all 200 loci:",
    all(get.fitch.n.mts(Xb, tb) == sankoff(tb, d.b, site = "site")[attr(d.b, "index")]), "\n")
```

Output on `master` (`f44fe94`, CRAN phangorn 2.12.1):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

star tree (0,0,1,1), exact score = 2:
  get.fitch.n.mts(), 8 calls after set.seed(123): 1 2 2 2 2 2 2 2 
  get.fitch.n.mts() after set.seed(1), (2), (3):  1 2 1 
  runif(1) after set.seed(1): without call = 0.265509 | after call = 0.991906 

30-tip tree, 14 internal nodes (is.binary: FALSE ), 200 loci:
  loci differing from exact sankoff score (seeds 1, 2, 3): 77 76 76 
  total substitution counts (exact = 1657 ):        1568 1556 1564 
  calls identical across seeds 1..3: FALSE 

binary 30-tip tree: get.fitch.n.mts == sankoff at all 200 loci: TRUE 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`02162f9d`](https://github.com/MrTomRod/treeWAS/commit/02162f9d0ba3c861fb1e08fc58be77e695ff94fd), CRAN phangorn 2.12.1):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

star tree (0,0,1,1), exact score = 2:
  get.fitch.n.mts(), 8 calls after set.seed(123): 2 2 2 2 2 2 2 2 
  get.fitch.n.mts() after set.seed(1), (2), (3):  2 2 2 
  runif(1) after set.seed(1): without call = 0.265509 | after call = 0.265509 

30-tip tree, 14 internal nodes (is.binary: FALSE ), 200 loci:
  loci differing from exact sankoff score (seeds 1, 2, 3): 0 0 0 
  total substitution counts (exact = 1657 ):        1657 1657 1657 
  calls identical across seeds 1..3: TRUE 

binary 30-tip tree: get.fitch.n.mts == sankoff at all 200 loci: TRUE 
```

Running the same script against phangorn development `main` (3.0.0.1) produced identical output before and after.

## Root cause

[R/fitch.R#L114](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/fitch.R#L114):

```r
fitch.unique <- phangorn::fitch(tree, x.phyDat, site="site")
```

In `phangorn`, `fitch()` calls `if (!all(is.binary(tree))) tree <- multi2di(tree)` (default `random = TRUE`), whereas `phangorn::sankoff()` handles multifurcating trees natively with unit costs and matches `fitch()` on binary trees.

## Fix

Commit [`02162f9d0ba3c861fb1e08fc58be77e695ff94fd`](https://github.com/MrTomRod/treeWAS/commit/02162f9d0ba3c861fb1e08fc58be77e695ff94fd) ("get.fitch.n.mts: deterministic exact substitution counts on non-binary trees").

Call `phangorn::sankoff(tree, x.phyDat, site = "site")` when `!all(ape::is.binary(tree))`, keeping `phangorn::fitch(tree, x.phyDat, site = "site")` unchanged for binary trees.

## Verification

Measured in R 4.5.2 (ape 5.8.1) with both CRAN phangorn 2.12.1 and phangorn `main` (3.0.0.1):

* **Binary trees (100 random rooted and unrooted binary trees, 5–35 tips, 50 loci each, 25% with NAs):** `get.fitch.n.mts()` on the PR branch is `identical()` to `master` in **100 / 100** cases (CRAN phangorn 2.12.1).
* **Non-binary trees (100 random polytomous trees, 6–35 tips, 40 loci each = 4000 sites):**
  * CRAN phangorn 2.12.1, `master`: differs from exact `sankoff` at **673 / 4000** sites; advances RNG in **100 / 100** trees; differs between `set.seed(1)` and `set.seed(2)` in **93 / 100** trees.
  * CRAN phangorn 2.12.1, PR branch: differs from exact `sankoff` at **0 / 4000** sites; advances RNG in **0 / 100** trees; differs across seeds in **0 / 100** trees.
  * phangorn `main` (3.0.0.1), PR branch: **0 / 4000** sites differ, **0 / 100** RNG advances, **0 / 100** seed differences.

## Impact

Measured with the script above: on the 4-tip star tree `get.fitch.n.mts()` varies between `1` and `2` depending on RNG state on `master` (versus constant `2` with the fix); on the 30-tip polytomous tree with 200 loci, 76–77 of 200 loci are underestimated on `master` (total substitutions 1556–1568 depending on seed, versus exact 1657 across all seeds with the fix). Binary trees are completely unaffected.
