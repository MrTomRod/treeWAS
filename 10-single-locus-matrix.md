> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `treeWAS()` fails on single-locus `snps` matrices (row/column subsets drop matrix dimensions)

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

When `snps` has a single column (`ncol(snps) == 1`, or is reduced to one column after filtering/chunking), `treeWAS()` and `asr()` / `get.ancestral.pars()` drop the matrix to a vector on row and column subsetting (`snps[ord, ]`, `snps[-which(...), ]`, `snps[, CHUNKS[[i]]]`, `snps.rec[, index]`, `t(snps.rec[, seq(2, ...)])`, etc.). On `master`, this fails immediately with `Unable to rearrange snps such that rownames(snps) match content and order of tree$tip.label` whenever rows are reordered, and further down the pipeline with `dimnames` / dimension errors even when rows are already in tree order.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `Unable to rearrange`, `single`, `drop`, `dimnames`. No existing report of single-column `snps` matrices.

## Reproducer

[`reproducers/10-single-locus-matrix.R`](reproducers/10-single-locus-matrix.R) (needs only `ape`, `phangorn`, and `treeWAS`). Runs `treeWAS()` on a 40-tip simulated dataset with 1-locus and 2-locus `snps` matrices (rows shuffled relative to `tree$tip.label`), under both `parsimony` and `ML` reconstruction.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## Self-contained 40-tip tree, binary phenotype, single-locus vs two-locus snps matrix
## (rows shuffled relative to tree$tip.label to exercise the reordering path as well)
sim <- suppressWarnings(coalescent.sim(n.ind = 40, n.snps = 10, n.subs = 1, n.snps.assoc = 1, assoc.prob = 100,
                                       n.phen.subs = 6, plot = FALSE, seed = 17))
tree <- sim$tree
snps <- sim$snps; colnames(snps) <- paste0("L", seq_len(ncol(snps)))
phen <- sim$phen - 1; names(phen) <- names(sim$phen)
set.seed(3); ord <- sample(nrow(snps)); snps <- snps[ord, , drop = FALSE]; phen <- phen[ord]

cat("\nRunning treeWAS() with 1-locus and 2-locus snps matrices (parsimony and ML):\n")
for (rec in c("parsimony", "ML")) {
  for (cols in list(1L, 1:2)) {
    s <- snps[, cols, drop = FALSE]
    res <- tryCatch({
      out <- NULL
      invisible(capture.output(suppressWarnings(suppressMessages(
        out <- treeWAS(s, phen, tree, seed = 1,
                       snps.reconstruction = rec, snps.sim.reconstruction = rec,
                       n.snps.sim = 20L * ncol(s),
                       plot.tree = FALSE, plot.manhattan = FALSE,
                       plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
      sprintf("ok (n.sim = %d, terminal thresh = %.4f, score[1] = %.4f)",
              length(out$terminal$corr.sim), out$terminal$sig.thresh, out$terminal$corr.dat[1])
    }, error = function(e) paste("Error:", conditionMessage(e)))
    cat(sprintf("  rec = %-9s | ncol = %d : %s\n", rec, ncol(s), res))
  }
}
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Running treeWAS() with 1-locus and 2-locus snps matrices (parsimony and ML):
  rec = parsimony | ncol = 1 : Error: Unable to rearrange snps such that rownames(snps) match content and order of tree$tip.label.
            Please check that these match.
  rec = parsimony | ncol = 2 : ok (n.sim = 40, terminal thresh = 0.6500, score[1] = 0.5500)
  rec = ML        | ncol = 1 : Error: Unable to rearrange snps such that rownames(snps) match content and order of tree$tip.label.
            Please check that these match.
  rec = ML        | ncol = 2 : ok (n.sim = 40, terminal thresh = 0.6500, score[1] = 0.5500)
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`a3a21cbc`](https://github.com/MrTomRod/treeWAS/commit/a3a21cbc32dac623068bca49cd242efe16d05bb5)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Running treeWAS() with 1-locus and 2-locus snps matrices (parsimony and ML):
  rec = parsimony | ncol = 1 : ok (n.sim = 20, terminal thresh = 0.6905, score[1] = 0.5500)
  rec = parsimony | ncol = 2 : ok (n.sim = 40, terminal thresh = 0.6500, score[1] = 0.5500)
  rec = ML        | ncol = 1 : ok (n.sim = 20, terminal thresh = 0.6905, score[1] = 0.5500)
  rec = ML        | ncol = 2 : ok (n.sim = 40, terminal thresh = 0.6500, score[1] = 0.5500)
```

## Root cause

Matrix subsets without `drop = FALSE` in:
* `R/treeWAS.R`: row/column removal and reordering ([L854](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L854), [L971](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L971), [L979](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L979), [L1062](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1062), [L1072](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1072), [L1097-L1118](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1097-L1118), [L1136](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1136), [L1150](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1150)), chunk splitting ([L1735-L1739](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1735-L1739)), and chunk expansion ([L2068-L2074](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2068-L2074)).
* `R/reconstruct.R`: tip reordering and index expansion in `asr()` ([L96](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L96), [L344](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L344), [L371](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L371)) and `get.ancestral.pars()` ([L742](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L742), [L800](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L800), [L815](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L815)).

## Fix

Commit [`a3a21cbc32dac623068bca49cd242efe16d05bb5`](https://github.com/MrTomRod/treeWAS/commit/a3a21cbc32dac623068bca49cd242efe16d05bb5) ("Single-locus snps matrices: keep matrices as matrices (drop = FALSE)").

Add `drop = FALSE` to each of those matrix subsets in `R/treeWAS.R` and `R/reconstruct.R`. No judgement call.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): single-locus matrices now succeed for both `parsimony` and `ML` reconstruction and produce the same observed terminal score for locus 1 (`0.5500`) as the 2-locus matrix.
* For matrices with `>= 2` columns, `drop = FALSE` is a no-op.

## Impact

Measured with the script above: allows `treeWAS()` to run on 1-column `snps` matrices (or when column filtering or chunking leaves a single column) instead of failing with dimension-drop errors.
