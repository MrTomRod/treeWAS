> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `treeWAS()`: NA pattern copied to simulated SNPs is wrong when every locus has the same number (> 1) of missing values (`sapply()` returns a matrix)

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

When the SNP matrix contains `NA`s, `treeWAS()` copies the missing-value positions of the real loci onto the simulated loci. It collects those row positions with `sapply(1:ncol(snps), function(e) which(is.na(snps[, e])))`. If every locus has the same number `k > 1` of `NA`s, `sapply()` simplifies the result to a `k × ncol(snps)` matrix instead of a list. Subsequent `rep()` and `[[e]]` indexing then iterate over the flattened vector of matrix elements, giving each simulated locus a single `NA` in the wrong row instead of the `k` missing positions of its real counterpart. The null distribution is then computed under a different missingness pattern than the observed data.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `NA`, `sapply`, `missing`. No existing report of this.

## Reproducer

[`reproducers/03-na-pattern-sapply.R`](reproducers/03-na-pattern-sapply.R) (needs only `ape`, `phangorn`, and `treeWAS`). Part A runs the isolated `sapply` lines from `treeWAS()` on 5 individuals and 3 loci with 2 `NA`s each; Part B runs `treeWAS()` end-to-end on simulated data (40 individuals, 100 loci, 3 associated) with exactly 2 `NA`s in every locus versus a control with 1 extra `NA` in a single locus (unequal counts, so `sapply()` returns a list).

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## Part A: isolated NA-masking lines from treeWAS() (5 individuals, 3 loci with 2 NAs each, 6 simulated loci)
snps.a <- matrix(c(NA, NA, 1, 0, 1,   1, NA, NA, 0, 0,   0, 1, 1, NA, NA), nrow = 5)
snps.sim.a <- matrix(0, nrow = 5, ncol = 6)
ss.nr <- nrow(snps.sim.a)
NA.tab <- sapply(c(1:ncol(snps.a)), function(e) which(is.na(snps.a[, e])))
cat("\nPart A (isolated sapply expression): class(NA.tab) =", class(NA.tab)[1], "\n")
NA.tab <- rep(NA.tab, ceiling(ncol(snps.sim.a) / ncol(snps.a)))[1:ncol(snps.sim.a)]
col.inds <- sapply(c(1:length(NA.tab)), function(e) NA.tab[[e]] + ((e - 1) * ss.nr))
snps.sim.a[unlist(col.inds)] <- NA
print(snps.sim.a)

## Part B: end-to-end treeWAS() on 40 individuals, 100 loci, exactly 2 NAs in every locus
##         vs the same matrix with 1 extra NA in locus 1 (unequal NA counts -> control)
sim <- suppressWarnings(coalescent.sim(n.ind = 40, n.snps = 100, n.subs = 1, n.snps.assoc = 3, assoc.prob = 100,
                                       n.phen.subs = 8, plot = FALSE, seed = 123))
phen <- sim$phen - 1; names(phen) <- names(sim$phen)
snps <- sim$snps; colnames(snps) <- paste0("L", seq_len(ncol(snps)))
set.seed(2); for (j in seq_len(ncol(snps))) snps[sample(nrow(snps), 2), j] <- NA

run <- function(s) {
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(s, phen, sim$tree, seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  out
}
out2 <- run(snps)
snps3 <- snps; snps3[which(!is.na(snps3[, 1]))[1], 1] <- NA
out3 <- run(snps3)

cat("\nPart B (treeWAS end-to-end):\n")
cat("  NAs in every locus: 2           | NAs per locus: 2 (99 loci) and 3 (1 locus)\n")
for (t in c("terminal", "simultaneous", "subsequent")) {
  n2 <- if (is.data.frame(out2[[t]]$sig.snps)) nrow(out2[[t]]$sig.snps) else 0L
  n3 <- if (is.data.frame(out3[[t]]$sig.snps)) nrow(out3[[t]]$sig.snps) else 0L
  cat(sprintf("  %-13s threshold %.3f, %2d significant | threshold %.3f, %2d significant\n",
              t, out2[[t]]$sig.thresh, n2, out3[[t]]$sig.thresh, n3))
}
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Part A (isolated sapply expression): class(NA.tab) = matrix 
     [,1] [,2] [,3] [,4] [,5] [,6]
[1,]   NA    0    0    0    0    0
[2,]    0   NA   NA    0    0    0
[3,]    0    0    0   NA    0    0
[4,]    0    0    0    0   NA    0
[5,]    0    0    0    0    0   NA

Part B (treeWAS end-to-end):
  NAs in every locus: 2           | NAs per locus: 2 (99 loci) and 3 (1 locus)
  terminal      threshold 0.825,  3 significant | threshold 0.800,  3 significant
  simultaneous  threshold 1.500,  3 significant | threshold 1.500,  3 significant
  subsequent    threshold 0.838,  2 significant | threshold 0.825,  2 significant
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`029a08b7`](https://github.com/MrTomRod/treeWAS/commit/029a08b7a8cbc751e6004a73beefca42f8d7bb6a)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Part A (isolated sapply expression): class(NA.tab) = matrix 
     [,1] [,2] [,3] [,4] [,5] [,6]
[1,]   NA    0    0    0    0    0
[2,]    0   NA   NA    0    0    0
[3,]    0    0    0   NA    0    0
[4,]    0    0    0    0   NA    0
[5,]    0    0    0    0    0   NA

Part B (treeWAS end-to-end):
  NAs in every locus: 2           | NAs per locus: 2 (99 loci) and 3 (1 locus)
  terminal      threshold 0.800,  3 significant | threshold 0.800,  3 significant
  simultaneous  threshold 1.500,  3 significant | threshold 1.500,  3 significant
  subsequent    threshold 0.825,  2 significant | threshold 0.825,  2 significant
```

## Root cause

[R/treeWAS.R#L1908-L1915](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1908-L1915):

```r
if(any(is.na(snps))){
  ss.nr <- nrow(snps.sim)
  NA.tab <- sapply(c(1:ncol(snps)), function(e) which(is.na(snps[,e])))
  NA.tab <- rep(NA.tab, ceiling(ncol(snps.sim)/ncol(snps)))[1:ncol(snps.sim)]
  col.inds <- sapply(c(1:length(NA.tab)), function(e) NA.tab[[e]]+((e-1)*ss.nr))
  snps.sim[unlist(col.inds)] <- NA
}
```

`sapply()` simplifies to a matrix whenever every element has the same length `k > 1`, so `rep(NA.tab, ...)` and `NA.tab[[e]]` operate on individual integers rather than per-locus index vectors.

## Fix

Commit [`029a08b7a8cbc751e6004a73beefca42f8d7bb6a`](https://github.com/MrTomRod/treeWAS/commit/029a08b7a8cbc751e6004a73beefca42f8d7bb6a) ("treeWAS: NA pattern of the simulated snps when all loci have the same number of NAs").

Use `lapply()` instead of `sapply()` for both `NA.tab` and `col.inds`. No judgement call.

## Verification

* Reproducer Part B above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): on `master` the 2-NAs-per-locus run produces different thresholds (`0.825` / `0.838`) than the 1-extra-NA control (`0.800` / `0.825`); on the PR branch both match (`0.800` / `0.825`).
* When NA counts vary across loci (or when no NAs are present), `lapply()` produces the exact same `unlist(col.inds)` indices as `sapply()`.

## Impact

Measured with Part B above (40 individuals, 100 loci, 2 NAs per locus): terminal threshold shifts from `0.825` (`master`) to `0.800` (fix, matching the unequal-NA control), and subsequent threshold from `0.838` to `0.825`; significant counts remain 3 (terminal), 3 (simultaneous), and 2 (subsequent) in this simulated dataset. Affects any input matrix in which every column happens to have the same number `k > 1` of missing entries.
