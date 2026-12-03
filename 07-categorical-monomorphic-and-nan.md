> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Categorical phenotypes: monomorphic loci abort `chisq.test()` and `NaN` null scores abort `get.sig.snps()`

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

With `phen.type = "categorical"`, `terminal.test()` and `subsequent.test()` call `chisq.test(x = ..., y = ..., correct = FALSE)` on every locus. If any locus (real, or simulated after NA masking) has fewer than two distinct genotypes among non-missing individuals, `chisq.test()` throws an error (`'x' and 'y' must have at least 2 levels`) and aborts the entire `treeWAS()` run after simulation has completed. Separately, if `corr.sim` contains `NaN` (which can occur with `correct.prop = TRUE` when a simulated locus is constant), `get.sig.snps()` stops inside `quantile()` / `density()` with `missing values and NaN's not allowed if 'na.rm' is FALSE`.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `chisq.test`, `at least 2 levels`, `categorical`.

* #63 (closed, "input data"): a user analysing a categorical phenotype reports the exact error `Error in chisq.test(x = Pd, y = Sd[, e], correct = F) : 'x' and 'y' must have at least 2 levels`.

## Reproducer

[`reproducers/07-categorical-monomorphic-and-nan.R`](reproducers/07-categorical-monomorphic-and-nan.R) (needs only `ape`, `phangorn`, and `treeWAS`). Part 1 runs `treeWAS(..., phen.type = "categorical", test = "terminal")` on 40 individuals and 30 simulated loci, then repeats after appending one all-zero locus. Part 2 calls `get.sig.snps()` directly with 2 `NaN` entries among 200 null scores.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. Monomorphic locus in a categorical analysis
sim <- suppressWarnings(coalescent.sim(n.ind = 40, n.snps = 30, n.subs = 1, n.snps.assoc = 2, assoc.prob = 100,
                                       n.phen.subs = 8, plot = FALSE, seed = 5))
snps <- sim$snps; colnames(snps) <- paste0("L", seq_len(ncol(snps)))
set.seed(1); phen <- sample(c("red", "green", "blue"), 40, replace = TRUE); names(phen) <- rownames(snps)

run <- function(s) tryCatch({
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(s, phen, sim$tree, phen.type = "categorical", test = "terminal", seed = 1,
                   plot.tree = FALSE, plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  paste0("ok: terminal threshold ", round(out$terminal$sig.thresh, 3),
         ", score of last locus ", round(tail(out$terminal$corr.dat, 1), 3))
}, error = function(e) paste("Error:", conditionMessage(e)))

cat("\n1. Categorical analysis with and without a constant (all-0) locus:\n")
cat("  no constant locus:          ", run(snps), "\n")
cat("  one all-0 locus appended:   ", run(cbind(snps, const = 0)), "\n")

## 2. NaN null scores passed to get.sig.snps()
set.seed(1); corr.sim <- abs(rnorm(200)); corr.sim[c(5, 77)] <- NaN
corr.dat <- c(a = 0.5, b = 3, c = 0.1)
r <- tryCatch({
  out <- NULL
  invisible(capture.output(
    out <- get.sig.snps(corr.dat, corr.sim, snps.names = names(corr.dat), test = "terminal",
                        p.value = 0.05, p.value.correct = FALSE, p.value.by = "count")))
  paste("ok: threshold", round(out$sig.thresh, 3), "| length(corr.sim) returned:", length(out$corr.sim))
}, error = function(e) paste("Error:", conditionMessage(e)))
cat("\n2. get.sig.snps() with 2 NaN among 200 null scores:\n  ", r, "\n")
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

1. Categorical analysis with and without a constant (all-0) locus:
  no constant locus:           ok: terminal threshold 0.409, score of last locus 0.085 
  one all-0 locus appended:    Error: 'x' and 'y' must have at least 2 levels 

2. get.sig.snps() with 2 NaN among 200 null scores:
   Error: missing values and NaN's not allowed if 'na.rm' is FALSE 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`c9b1c4b4`](https://github.com/MrTomRod/treeWAS/commit/c9b1c4b44f603b93402a5c66d9354f4b53db1199)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

1. Categorical analysis with and without a constant (all-0) locus:
  no constant locus:           ok: terminal threshold 0.409, score of last locus 0.085 
  one all-0 locus appended:    ok: terminal threshold 0.409, score of last locus 0 

2. get.sig.snps() with 2 NaN among 200 null scores:
   ok: threshold 1.876 | length(corr.sim) returned: 200 
```

## Root cause

* [R/terminal.test.R#L111-L112](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/terminal.test.R#L111-L112) and [R/subsequent.test.R#L129-L130](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/subsequent.test.R#L129-L130): `chisq.test()` is wrapped in `suppressWarnings()`, which does not catch errors when either factor has `< 2` levels.
* [R/get.sig.snps.R#L379-L410](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/get.sig.snps.R#L379-L410): `quantile(abs(corr.sim), ...)` and `density(abs(corr.sim))` are called without filtering `NA`/`NaN` entries.

## Fix

Commit [`c9b1c4b44f603b93402a5c66d9354f4b53db1199`](https://github.com/MrTomRod/treeWAS/commit/c9b1c4b44f603b93402a5c66d9354f4b53db1199) ("categorical scores: no error on a monomorphic locus; NaN null scores are left out of the null").

* Add internal helper `.chisq.stat(x, y)` in `R/utils.R`: returns `0` when fewer than 2 distinct values remain among `!is.na(x) & !is.na(y)`, otherwise `chisq.test(x = x, y = y, correct = FALSE)$statistic`; call it from `terminal.test()` and `subsequent.test()`.
* In `get.sig.snps()`, filter `corr.sim <- corr.sim[!is.na(corr.sim)]` before computing thresholds and p-values while preserving the original vector in the returned list element `corr.sim`.

Judgement calls: returning score `0` for a constant locus (no association) rather than `NA` or dropping the locus up front; keeping the original `corr.sim` in the output list while excluding `NA`/`NaN` from the empirical null.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): appending an all-zero locus no longer aborts and gives score `0` with the same terminal threshold (`0.409`); `get.sig.snps()` with 2 `NaN` null scores completes with threshold `1.876` and preserves `length(corr.sim) == 200`.
* When all loci are polymorphic and no null scores are `NaN`, `.chisq.stat()` and `get.sig.snps()` execute the exact same computations as `master`.

## Impact

Measured with the script above: avoids crashes in categorical analyses containing any monomorphic locus (real or simulated after NA masking) and in `get.sig.snps()` whenever `corr.sim` contains `NaN` values.
