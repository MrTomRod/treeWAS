> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Categorical pairwise step: `r.toKeep` mutated by `simultaneous` leaks into subsequent tests and the pair contingency table

*Kind: bug fix (contains a judgement call; placed last in the PR). Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

Inside the categorical pairwise loop (`for (t in 1:length(TEST))`), `r.toKeep` and `r.toKeep.rec` are initialised to the individuals / nodes belonging to the current phenotype pair `pairs[p, ]`. When `TEST[[t]] == "simultaneous"`, the loop overwrites `r.toKeep <- 1:length(ph)` and `r.toKeep.rec <- 1:length(pr)` and never resets them. This has three consequences:

1. **Pair contingency table leaks all phenotype levels:** After the loop, `snps.toKeep <- snps[r.toKeep, snps.sig]` builds the `G0P`/`G1P` table for pair `B_A` using all individuals (showing columns for level `C` as well) when `"simultaneous"` ran, versus only `A` and `B` when `"simultaneous"` did not run.
2. **Test results depend on the order and combination of `test`:** Passing `test = c("simultaneous", "terminal")` runs `terminal` on all individuals instead of only the pair's individuals (changing the `correct.prop = TRUE` marginal denominator `colSums(1 - Sd) * colSums(Sd)`). Passing `test = "subsequent"` alone runs `subsequent` on `r.toKeep.rec` (pair nodes only), whereas passing `test = c("terminal", "simultaneous", "subsequent")` runs `subsequent` on all nodes (because `"simultaneous"` overwrote `r.toKeep.rec` first).

**Judgement call:** Fixing the leak requires deciding which rows each pairwise test should use:
* `simultaneous.test()` indexes `snps.rec[edges[, 1], ]` using tree node numbers, so it *must* receive all nodes (with non-pair nodes set to `NA` in `phen.reconstruction = pr`).
* `terminal.test(correct.prop = TRUE, categorical = FALSE)` and the pair contingency table clearly operate on the individuals of the pair (`r.toKeep`).
* `subsequent.test(correct.prop = TRUE, categorical = FALSE)` does *not* index `edges` (it computes the phi coefficient directly over rows of `Sx` and `Px`, where `colSums(1 - Sx)` includes rows whose `Px` is `NA`). In commit [`d7bef64c`](https://github.com/MrTomRod/treeWAS/commit/d7bef64c2eb02ed797649b7288606596ceeff494), `subsequent` receives all nodes (matching what `master`'s default 3-test run `c("terminal", "simultaneous", "subsequent")` produces, while making `test = "subsequent"` alone give the same result). An equally defensible alternative would be to pass only `r.toKeep.rec` (the pair's nodes) to `subsequent.test` when `correct.prop = TRUE`, which would match `terminal` more closely but change the pairwise `subsequent` scores relative to the default 3-test run on `master`. This commit is placed last on the branch so it can easily be adjusted or dropped independently of commits 1–10.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `pairwise`, `r.toKeep`, `categorical`. No existing report found.

## Reproducer

[`reproducers/11-categorical-pairwise-row-selection.R`](reproducers/11-categorical-pairwise-row-selection.R) (needs only `ape`, `phangorn`, and `treeWAS`). Runs `treeWAS(..., phen.type = "categorical")` on the same 80-individual, 120-locus, 3-level (`A`, `B`, `C`) dataset (individuals already in tree order so alignment is not involved) with three `test` arguments: (1) default `c("terminal", "simultaneous", "subsequent")`, (2) reversed `c("simultaneous", "terminal")`, and (3) `"subsequent"` alone.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 80 individuals, 120 loci (8 associated); 3-level phenotype A/B/C
sim <- suppressWarnings(coalescent.sim(n.ind = 80, n.snps = 120, n.subs = 1, n.snps.assoc = 8, assoc.prob = 100,
                                       n.phen.subs = 10, plot = FALSE, seed = 21))
tree <- sim$tree; snps <- sim$snps; colnames(snps) <- seq_len(ncol(snps))
set.seed(2); phen <- ifelse(sim$phen == 2, "A", "B"); phen[sample(80, 20)] <- "C"; names(phen) <- names(sim$phen)

run <- function(test) {
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(snps, phen, tree, phen.type = "categorical", test = test, seed = 1,
                   plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  out
}

## 1. Default test order: c("terminal", "simultaneous", "subsequent")
##    Look at the pair B_A contingency columns: should have only A and B, not C!
o.def <- run(c("terminal", "simultaneous", "subsequent"))
d.def <- o.def$pairwise$pairwise.combined[["B_A"]]
cat("\n1. Default test order c('terminal','simultaneous','subsequent'), pair B_A, locus 3:\n")
print(d.def[1, c("SNP.locus", "terminal", "subsequent", grep("^G[01]P", colnames(d.def), value = TRUE))])

## 2. Reversed order: c("simultaneous", "terminal") -> simultaneous mutates r.toKeep before terminal runs
o.rev <- run(c("simultaneous", "terminal"))
d.rev <- o.rev$pairwise$pairwise.combined[["B_A"]]
cat("\n2. Reversed test order c('simultaneous','terminal'), pair B_A, locus 3:\n")
print(d.rev[1, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d.rev), value = TRUE))])
cat("   terminal score identical regardless of test order? ",
    identical(d.def$terminal, d.rev$terminal), "\n")

## 3. test = "subsequent" alone vs together with "simultaneous"
o.sub <- run("subsequent")
d.sub <- o.sub$pairwise$pairwise.combined[["B_A"]]
cat("\n3. test = 'subsequent' alone, pair B_A, locus 3:\n")
print(d.sub[1, c("SNP.locus", "subsequent", grep("^G[01]P", colnames(d.sub), value = TRUE))])
cat("   subsequent score identical whether 'simultaneous' ran before it or not? ",
    isTRUE(all.equal(d.def$subsequent, d.sub$subsequent)), "\n")
```

Output on `master` (`f44fe94`, and identically on commit 10 right before this commit):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

1. Default test order c('terminal','simultaneous','subsequent'), pair B_A, locus 3:
  SNP.locus terminal subsequent G0PA G1PA G0PB G1PB G0PC G1PC
3         3       -1 -0.7878864    0   34   26    0    8   12

2. Reversed test order c('simultaneous','terminal'), pair B_A, locus 3:
  SNP.locus   terminal G0PA G1PA G0PB G1PB G0PC G1PC
3         3 -0.7518094    0   34   26    0    8   12
   terminal score identical regardless of test order?  FALSE 

3. test = 'subsequent' alone, pair B_A, locus 3:
  SNP.locus subsequent G0PA G1PA G0PB G1PB
3         3         -1    0   34   26    0
   subsequent score identical whether 'simultaneous' ran before it or not?  FALSE 
```

Output on the PR branch (`fix/reference-fixes`, commit [`d7bef64c`](https://github.com/MrTomRod/treeWAS/commit/d7bef64c2eb02ed797649b7288606596ceeff494)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

1. Default test order c('terminal','simultaneous','subsequent'), pair B_A, locus 3:
  SNP.locus terminal subsequent G0PA G1PA G0PB G1PB
3         3       -1 -0.7878864    0   34   26    0

2. Reversed test order c('simultaneous','terminal'), pair B_A, locus 3:
  SNP.locus terminal G0PA G1PA G0PB G1PB
3         3       -1    0   34   26    0
   terminal score identical regardless of test order?  TRUE 

3. test = 'subsequent' alone, pair B_A, locus 3:
  SNP.locus subsequent G0PA G1PA G0PB G1PB
3         3 -0.7878864    0   34   26    0
   subsequent score identical whether 'simultaneous' ran before it or not?  TRUE 
```

## Root cause

[R/treeWAS.R#L2532-L2554](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2532-L2554):

```r
r.toKeep <- which(!is.na(ph))
r.toKeep.rec <- which(!is.na(pr))
...
for(t in 1:length(TEST)){
  if(TEST[[t]] == "simultaneous"){
    r.toKeep <- c(1:length(ph))
    r.toKeep.rec <- c(1:length(pr))
  }
  assoc.scores <- get.assoc.scores(snps = snps[r.toKeep, snps.sig], ...)
```

Mutating `r.toKeep` and `r.toKeep.rec` inside the loop leaks the change to all subsequent iterations of `for (t ...)` and to the pair contingency table at [L2624](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2624).

## Fix

Commit [`d7bef64c2eb02ed797649b7288606596ceeff494`](https://github.com/MrTomRod/treeWAS/commit/d7bef64c2eb02ed797649b7288606596ceeff494) ("treeWAS: categorical pairwise step: do not leak row selection across tests").

Keep `r.toKeep <- which(!is.na(ph))` immutable; compute `rows <- if (TEST[[t]] == "terminal") r.toKeep else c(1:length(ph))` per test; pass all reconstruction nodes (`snps.rec[, snps.sig, drop = FALSE]`, `snps.sim.rec`, `pr`) to `get.assoc.scores()`; and build the pair contingency table over `r.toKeep` (only the pair's individuals).

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): pair `B_A` contingency table now consistently shows only `A` and `B` (`G0PA`, `G1PA`, `G0PB`, `G1PB`), `terminal` scores are invariant to test ordering (`-1` vs `-0.7518` before), and `subsequent` scores are invariant to whether `simultaneous` also ran (`-0.7879` in both cases).

## Impact

Measured with the script above (80 individuals, 120 loci, 3-level phenotype): on `master` (and on commit 10), pair `B_A` includes `G0PC`/`G1PC` in the default run, changing `test` order from `c("terminal", "simultaneous", "subsequent")` to `c("simultaneous", "terminal")` changes locus 3's pairwise terminal score from `-1` to `-0.7518`, and running `test = "subsequent"` alone gives `-1` versus `-0.7879` alongside `simultaneous`. With this commit, all three runs are consistent with each other.
