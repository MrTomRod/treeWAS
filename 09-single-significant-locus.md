> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `simultaneous.test()` and `subsequent.test()` fail on a single-locus matrix (crashes categorical pairwise step when exactly one locus is significant)

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

In `simultaneous.test()` and `subsequent.test()`, indexing the reconstructed SNP matrix by `snps.rec[edges[, 1], ]` and `snps.rec[edges[, 2], ]` omits `drop = FALSE`. When `snps.rec` has a single column, R drops the result to a vector, and the subsequent `colSums()` stops with `'x' must be an array of at least two dimensions`. This makes the categorical pairwise step (which runs on the significant loci only) fail whenever exactly one locus is significant. On `master`, this crashed for numeric locus names and was only hidden for non-numeric names because the pairwise step was silently skipped (write-up 08).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `two dimensions`, `colSums`, `single`, `pairwise`. No existing report found.

## Reproducer

[`reproducers/09-single-significant-locus.R`](reproducers/09-single-significant-locus.R) (needs only `ape`, `phangorn`, and `treeWAS`). Builds a 4-level categorical phenotype on 60 individuals and 100 loci where exactly one locus is significant, and runs `treeWAS(..., phen.type = "categorical")` with both non-numeric (`L1..L100`) and numeric (`1..100`) locus names.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## Categorical phenotype (4 levels = combination of genotypes at two loci) with exactly ONE significant locus
sim <- suppressWarnings(coalescent.sim(n.ind = 60, n.snps = 100, n.subs = 1, n.snps.assoc = 0, plot = FALSE, seed = 11))
snps <- sim$snps; tree <- sim$tree
fr <- colMeans(snps); j <- which(fr > 0.3 & fr < 0.7)[1:2]
phen <- c("A", "B", "C", "D")[1 + snps[, j[1]] + 2 * snps[, j[2]]]
names(phen) <- rownames(snps)

run <- function(s) tryCatch({
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(s, phen, tree, phen.type = "categorical", seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  paste0("ok; significant: ", paste(out$treeWAS.combined$treeWAS.combined, collapse = ","),
         "; pairwise pairs: ",
         if (is.null(out$pairwise$pairwise.combined)) "none" else paste(names(out$pairwise$pairwise.combined), collapse = " "))
}, error = function(e) paste("Error:", conditionMessage(e)))

s1 <- snps; colnames(s1) <- paste0("L", seq_len(ncol(s1)))
cat("\nnon-numeric locus names:   ", run(s1), "\n")
s2 <- snps; colnames(s2) <- seq_len(ncol(s2))
cat("numeric locus names 1..100:", run(s2), "\n")
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

non-numeric locus names:    ok; significant: L6; pairwise pairs: none 
numeric locus names 1..100: Error: 'x' must be an array of at least two dimensions 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`61c704bf`](https://github.com/MrTomRod/treeWAS/commit/61c704bfc7b31f4e22502e8c1410949a074deb7e)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

non-numeric locus names:    ok; significant: L6; pairwise pairs: D_B D_C D_A B_C B_A C_A 
numeric locus names 1..100: ok; significant: 6; pairwise pairs: D_B D_C D_A B_C B_A C_A 
```

## Root cause

* [R/simultaneous.test.R#L110](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/simultaneous.test.R#L110) and [L126](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/simultaneous.test.R#L126): `snps.rec[edges[,1], ] - snps.rec[edges[,2], ]` drops to a vector when `ncol(snps.rec) == 1`.
* [R/subsequent.test.R#L112-L113](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/subsequent.test.R#L112-L113): `Sa <- snps.rec[edges[,1], ]` and `Sd <- snps.rec[edges[,2], ]` drop to vectors when `ncol(snps.rec) == 1`.

## Fix

Commit [`61c704bfc7b31f4e22502e8c1410949a074deb7e`](https://github.com/MrTomRod/treeWAS/commit/61c704bfc7b31f4e22502e8c1410949a074deb7e) ("simultaneous.test, subsequent.test: keep the matrix a matrix for a single locus").

Add `drop = FALSE` to those three pairs of matrix subsets. No judgement call.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): both non-numeric and numeric locus names now complete and return pairwise tables for all 6 phenotype pairs (`D_B`, `D_C`, `D_A`, `B_C`, `B_A`, `C_A`).
* For matrices with `>= 2` columns, `drop = FALSE` is a no-op.

## Impact

Measured with the script above: prevents a crash whenever `simultaneous.test()` or `subsequent.test()` receives a single-column matrix, in particular whenever a categorical `treeWAS()` run yields exactly one significant locus.
