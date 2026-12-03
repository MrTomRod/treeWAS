> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Categorical phenotypes: misaligned contingency columns, pairwise step locus lookup by numeric coercion, and crash with `test = "terminal"`

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

In `treeWAS()` for `phen.type = "categorical"`, three clear bugs affect the contingency columns and the post-hoc pairwise step:

1. **Misaligned contingency counts (`G0P<level>`, `G1P<level>`):** Both the main `sig.snps` tables and the pairwise tables cross-tabulate `phen.input` — the phenotype vector in *input* order, before individuals are dropped or reordered — against `snps`, whose rows have been aligned to `tree$tip.label`. Whenever input order differs from tree tip order, all reported `G0P`/`G1P` counts (and pairwise terminal scores) are computed from mismatched individuals. In addition, if a genotype (`0` or `1`) does not occur at a locus, `table()` omits that row and makes the result matrix ragged.
2. **Pairwise locus lookup by `as.numeric()`:** The pairwise block computes `snps.sig <- sort(as.numeric(RES[[1]]$treeWAS.combined))` and uses the resulting integers as *column indices* of `snps`. With non-numeric locus names (such as `L1`, `gene_x`), `as.numeric()` returns `NA` and the pairwise step is silently skipped; with numeric names that differ from column positions, the wrong columns are analysed and reported (and `pw.sig` matches locus names against integer indices).
3. **Crash with `test = "terminal"`:** Phenotype pairs are constructed from `combn(unique(phen.rec[!is.na(phen.rec)]), m = 2)`. When only `test = "terminal"` is requested, `phen.rec` is `NULL`, so `combn()` throws `Error in combn(...) : n < m` after the main analysis has already finished.

(A separate row-selection issue in the same pairwise loop — which involves a judgement call — is split into commit 11 and documented in [11-categorical-pairwise-row-selection.md](11-categorical-pairwise-row-selection.md).)

## Related existing issues

Searched the issue tracker on 2026-12-03 for `G0P`, `contingency`, `categorical`, `pairwise`, `combn`.

* #80 and #87 (open): report unexpected `G0P`/`G1P` prevalence counts on binary phenotypes (a different code path; not claimed to be the same cause).

No existing report of these categorical bugs.

## Reproducer

[`reproducers/08-categorical-contingency-and-pairwise.R`](reproducers/08-categorical-contingency-and-pairwise.R) (needs only `ape`, `phangorn`, and `treeWAS`). Simulated 80-individual, 120-locus dataset with a 3-level phenotype (`A`, `B`, `C`) and rows shuffled relative to `tree$tip.label`: (a) main `sig.snps` contingency columns vs `table(phen, snps[, "3"])`; (b) `test = "terminal"` only; (c) non-numeric locus names `L1..L120`; (d) numeric locus names permuted relative to column positions.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 80 individuals, 120 loci (8 associated); 3-level phenotype; input order shuffled relative to tree$tip.label
sim <- suppressWarnings(coalescent.sim(n.ind = 80, n.snps = 120, n.subs = 1, n.snps.assoc = 8, assoc.prob = 100,
                                       n.phen.subs = 10, plot = FALSE, seed = 21))
tree <- sim$tree; snps <- sim$snps; colnames(snps) <- seq_len(ncol(snps))
set.seed(2); phen <- ifelse(sim$phen == 2, "A", "B"); phen[sample(80, 20)] <- "C"; names(phen) <- names(sim$phen)
set.seed(4); ord <- sample(80); snps <- snps[ord, ]; phen <- phen[ord]

run <- function(s, test = c("terminal", "simultaneous", "subsequent")) {
  out <- NULL
  st <- tryCatch({
    invisible(capture.output(suppressWarnings(suppressMessages(
      out <- treeWAS(s, phen, tree, phen.type = "categorical", test = test, seed = 1, plot.tree = FALSE,
                     plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
    "ok"
  }, error = function(e) paste("Error:", conditionMessage(e)))
  cat("  status:", st, "\n"); out
}

## (a) Main contingency table (G0P/G1P columns) when input order != tree tip order
cat("\n(a) Main terminal sig.snps contingency counts for locus 3 (input order == tree order:",
    identical(rownames(snps), tree$tip.label), "):\n")
o.a <- run(snps)
tab <- o.a$terminal$sig.snps
print(tab[tab$SNP.locus == 3, -(1:3)])
cat("  true counts table(phen, genotype) for locus 3:\n")
print(table(phen = phen, genotype = snps[, "3"]))

## (b) Pairwise step with test = "terminal" only (no reconstruction)
cat("\n(b) Pairwise step with test = 'terminal' only:\n")
o.b <- run(snps, "terminal")
if (!is.null(o.b$pairwise$pairwise.combined[["B_A"]])) {
  d <- o.b$pairwise$pairwise.combined[["B_A"]]
  print(d[1:3, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d), value = TRUE))])
} else cat("  pairwise results: none\n")

## (c) Non-numeric locus names L1..L120
s2 <- snps; colnames(s2) <- paste0("L", seq_len(ncol(s2)))
cat("\n(c) Pairwise step with non-numeric locus names L1..L120:\n")
o.c <- run(s2)
if (!is.null(o.c$pairwise$pairwise.combined[["B_A"]])) {
  d <- o.c$pairwise$pairwise.combined[["B_A"]]
  print(d[1:3, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d), value = TRUE))])
} else cat("  pairwise results: none\n")

## (d) Numeric locus names that are a permutation of 1..120 (not column positions)
set.seed(9); s3 <- snps; colnames(s3) <- sample(ncol(s3))
cat("\n(d) Numeric locus names permuted relative to column positions:\n")
o.d <- run(s3)
cat("  significant loci (by name):             ", sort(as.numeric(o.d$treeWAS.combined$treeWAS.combined)), "\n")
cat("  column positions of significant loci:   ", sort(match(o.d$treeWAS.combined$treeWAS.combined, colnames(s3))), "\n")
cat("  SNP.locus reported in pairwise table:   ", sort(o.d$pairwise$pairwise.combined[[1]]$SNP.locus), "\n")
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

(a) Main terminal sig.snps contingency counts for locus 3 (input order == tree order: FALSE ):
  status: ok 
  G0PA G1PA G0PB G1PB G0PC G1PC
3   13   21   12   14    9   11
  true counts table(phen, genotype) for locus 3:
    genotype
phen  0  1
   A  0 34
   B 26  0
   C  8 12

(b) Pairwise step with test = 'terminal' only:
  status: Error: n < m 
  pairwise results: none

(c) Pairwise step with non-numeric locus names L1..L120:
  status: ok 
  pairwise results: none

(d) Numeric locus names permuted relative to column positions:
  status: ok 
  significant loci (by name):              6 29 35 63 71 80 101 112 
  column positions of significant loci:    3 16 21 33 42 47 57 63 
  SNP.locus reported in pairwise table:    6 29 35 63 71 80 101 112 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`369e133c`](https://github.com/MrTomRod/treeWAS/commit/369e133cd6fac8f1e7ab0f9fb676e9abe8e07180) and commit [`d7bef64c`](https://github.com/MrTomRod/treeWAS/commit/d7bef64c2eb02ed797649b7288606596ceeff494)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

(a) Main terminal sig.snps contingency counts for locus 3 (input order == tree order: FALSE ):
  status: ok 
  G0PA G1PA G0PB G1PB G0PC G1PC
3    0   34   26    0    8   12
  true counts table(phen, genotype) for locus 3:
    genotype
phen  0  1
   A  0 34
   B 26  0
   C  8 12

(b) Pairwise step with test = 'terminal' only:
  status: ok 
   SNP.locus terminal G0PA G1PA G0PB G1PB
3          3       -1    0   34   26    0
16        16        1   34    0    0   26
21        21       -1    0   34   26    0

(c) Pairwise step with non-numeric locus names L1..L120:
  status: ok 
    SNP.locus terminal G0PA G1PA G0PB G1PB
L3          3       -1    0   34   26    0
L16        16        1   34    0    0   26
L21        21       -1    0   34   26    0

(d) Numeric locus names permuted relative to column positions:
  status: ok 
  significant loci (by name):              6 29 35 63 71 80 101 112 
  column positions of significant loci:    3 16 21 33 42 47 57 63 
  SNP.locus reported in pairwise table:    3 16 21 33 42 47 57 63 
```

## Root cause

All in `R/treeWAS.R`:
* [R/treeWAS.R#L829](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L829): `phen.input` is saved before reordering/dropping individuals, then used at [L2372](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2372) and [L2481](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2481) against tree-ordered `snps`.
* [R/treeWAS.R#L2478](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2478) and [L2615](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2615): `sort(as.numeric(RES[[1]]$treeWAS.combined))` coerces names to integers and treats them as column indices.
* [R/treeWAS.R#L2508](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2508): `combn(unique(phen.rec[!is.na(phen.rec)]), m = 2)` fails when `phen.rec` is `NULL` (terminal-only run).

## Fix

Commit [`369e133cd6fac8f1e7ab0f9fb676e9abe8e07180`](https://github.com/MrTomRod/treeWAS/commit/369e133cd6fac8f1e7ab0f9fb676e9abe8e07180) ("treeWAS: categorical phenotypes: aligned contingency tables, pairwise lookup by name, no reconstruction needed for terminal-only runs").

* Construct `phen.cat` once after individual filtering/alignment (`factor(phen.input[match(rownames(snps), names(phen.input))], levels = levels(as.factor(phen.input)))`) and use `.gp.counts()` so every locus produces all `2k` columns (`0` included).
* Look up significant loci by `sort(match(RES[[1]]$treeWAS.combined, colnames(snps)))` and match `pw.sig` against `colnames(snps)[snps.sig]`.
* Build phenotype pairs from the aligned tip phenotype labels (`unique(phen[!is.na(phen)])`) and guard `phen.rec` / `pr` operations with `if (!is.null(phen.rec))`.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): (a) all 6 contingency counts now match `table(phen, snps[, "3"])` (`0, 34, 26, 0, 8, 12` vs `13, 21, 12, 14, 9, 11` on `master`); (b) `test = "terminal"` completes instead of throwing `Error: n < m`; (c) non-numeric names `L1..L120` produce full pairwise tables instead of `none`; (d) permuted numeric names report the true column positions `3, 16, 21, 33, 42, 47, 57, 63` instead of the wrong columns `6, 29, 35, 63, 71, 80, 101, 112`.
* `R CMD check --no-manual --no-build-vignettes` introduces no new warnings or notes (`stats::setNames` is namespace-qualified).

## Impact

Measured with the script above (80 individuals, 120 loci, shuffled input order): fixes wrong contingency counts in every categorical analysis whose input order differs from `tree$tip.label`, fixes silent skipping of pairwise tests for all non-numeric locus names, prevents analysing wrong columns when numeric names differ from positions, and fixes the crash on `test = "terminal"`.
