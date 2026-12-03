> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `snp.sim()` propagates genotypes down the tree in an invalid order when internal node ids are not increasing from the root (e.g. after `phangorn::midpoint()`)

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

`snp.sim()` visits tree edges ordered by parent node id (`x <- ... which(tree$edge[,1] == ix[e])` over `ix = min:max` of the parent ids). That is a valid root-to-tips order only if every internal node has a larger id than its parent. Trees from `coalescent.tree.sim()` or rooted `ape::rtree()` satisfy this, but a tree rerooted by `phangorn::midpoint()` — which `treeWAS()` applies to every unrooted input tree — frequently does not. For an edge `p -> u` with `u < p` (`u` internal), the edges below `u` are processed *before* the edge into `u`: they copy the initial genotype of `u` (the root genotype), so substitutions on `p -> u` never reach the tips below `u`. The simulated null distribution is then wrong for every score whenever an unrooted input tree has this node numbering after midpoint rooting.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `midpoint`, `snp.sim`, `unrooted`.

* #24 and #46 (closed): discuss rooting requirements and suggest `midpoint()` as the remedy, which is the exact path that produces non-monotonic internal node ids.

No existing report of the edge-processing order in `snp.sim()`.

## Reproducer

[`reproducers/01-snp-sim-edge-order.R`](reproducers/01-snp-sim-edge-order.R) (needs only `ape`, `phangorn`, and `treeWAS`). An unrooted 12-tip tree is midpoint-rooted; an internal edge `A: p -> u` with `u < p` is identified; edge `A` and a tip edge `B` outside the clade below `u` are given length `1000` (all others `0.001`), so `snp.sim(n.subs = c("2" = 1))` places almost every locus's two substitutions on `A` and `B`. The script checks whether the simulated tip patterns reflect substitutions on both `A` and `B` or on `B` alone, and also measures how often `midpoint(unroot(rtree(n)))` produces an invalid parent-id order.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. An unrooted tree, midpoint-rooted as treeWAS() does.
##    After midpoint(), some internal node u has a smaller id than its parent p.
set.seed(2)
tr <- midpoint(unroot(rtree(12)))
e <- which(tr$edge[, 2] > Ntip(tr) & tr$edge[, 2] < tr$edge[, 1])
stopifnot(length(e) > 0)
A <- e[1]; u <- tr$edge[A, 2]
cat("\nedge", A, ": parent", tr$edge[A, 1], "-> child", u, "(child id < parent id)\n")

## Make exactly two edges (almost surely) mutate: A, and a tip edge B outside the clade below u
below <- function(node) Descendants(tr, node, type = "tips")[[1]]
B <- which(tr$edge[, 2] <= Ntip(tr) & !(tr$edge[, 2] %in% below(u)))[1]
tr$edge.length <- rep(1e-3, nrow(tr$edge)); tr$edge.length[c(A, B)] <- 1e3

## Expected tip pattern with substitutions on A and B: root state XOR (tips below A) XOR (tips below B);
## compare up to the unknown root state by normalising so the first tip is FALSE
tip.set <- function(edge.row) { v <- rep(FALSE, Ntip(tr)); v[below(tr$edge[edge.row, 2])] <- TRUE; v }
canon <- function(v) { if (v[1]) v <- !v; paste(as.integer(v), collapse = "") }
expected <- canon(xor(tip.set(A), tip.set(B)))
only.B   <- canon(tip.set(B))

sim <- snp.sim(n.snps = 500, n.subs = c(`2` = 1), tree = tr, seed = 1)
obs <- apply(sim$snps[tr$tip.label, ], 2, canon)
cat("loci (of 500) with tip pattern = substitutions on A and B :", sum(obs == expected), "\n")
cat("loci (of 500) with tip pattern = substitution on B only   :", sum(obs == only.B), "\n")

## 2. How common is an invalid parent-id order after midpoint()?
has.invalid <- function(tr) any(tr$edge[, 2] > Ntip(tr) & tr$edge[, 2] < tr$edge[, 1])
cat("\nfrequency of invalid parent-id order:\n")
set.seed(1)
for (n in c(10, 30, 100)) {
  inv.mid <- sum(replicate(200, has.invalid(midpoint(unroot(rtree(n))))))
  inv.rt  <- sum(replicate(200, has.invalid(rtree(n))))
  cat(sprintf("  n = %3d: unrooted + midpoint: %3d / 200;  rooted rtree(): %d / 200\n", n, inv.mid, inv.rt))
}
data(tree)
cat("  bundled tree (rooted:", is.rooted(tree), "): invalid:", has.invalid(tree),
    "; after unroot + midpoint:", has.invalid(midpoint(unroot(tree))), "\n")
cat("  coalescent.tree.sim(100): invalid:", has.invalid(coalescent.tree.sim(100, seed = 1)), "\n")
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

edge 11 : parent 19 -> child 18 (child id < parent id)
loci (of 500) with tip pattern = substitutions on A and B : 0 
loci (of 500) with tip pattern = substitution on B only   : 500 

frequency of invalid parent-id order:
  n =  10: unrooted + midpoint:  92 / 200;  rooted rtree(): 0 / 200
  n =  30: unrooted + midpoint: 115 / 200;  rooted rtree(): 0 / 200
  n = 100: unrooted + midpoint: 134 / 200;  rooted rtree(): 0 / 200
  bundled tree (rooted: TRUE ): invalid: FALSE ; after unroot + midpoint: FALSE 
  coalescent.tree.sim(100): invalid: FALSE 
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`60ec6946`](https://github.com/MrTomRod/treeWAS/commit/60ec69465f1185db09240def0fad89c6578a9fa6)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

edge 11 : parent 19 -> child 18 (child id < parent id)
loci (of 500) with tip pattern = substitutions on A and B : 500 
loci (of 500) with tip pattern = substitution on B only   : 0 

frequency of invalid parent-id order:
  n =  10: unrooted + midpoint:  92 / 200;  rooted rtree(): 0 / 200
  n =  30: unrooted + midpoint: 115 / 200;  rooted rtree(): 0 / 200
  n = 100: unrooted + midpoint: 134 / 200;  rooted rtree(): 0 / 200
  bundled tree (rooted: TRUE ): invalid: FALSE ; after unroot + midpoint: FALSE 
  coalescent.tree.sim(100): invalid: FALSE 
```

## Root cause

[R/snp.sim.R#L79-L81](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L79-L81):

```r
ix <- c(min(tree$edge[,1]):max(tree$edge[,1]))
## Get for loop index of rows in tree$edge[,1], in pairs (if binary tree), from lowest to highest:
x <- as.vector(unlist(sapply(c(1:length(ix)), function(e) which(tree$edge[,1] == ix[e]))))
```

All nodes are initialised to `gen.root` ([R/snp.sim.R#L320](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L320)), and edges are then walked in order `x` ([L333](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L333) and [L498](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L498)). `treeWAS()` midpoint-roots unrooted trees at [R/treeWAS.R#L881-L883](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L881-L883), and `reorder.phylo(tree, "pruningwise")` does not renumber internal nodes. When an edge `p -> u` has `u < p`, the children of `u` read `snps[[u]]` before the edge into `u` has been visited, copying `gen.root`.

(The same `ix`/`x` expression also appears in `.get.locus()` at [R/snp.sim.R#L967-L969](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L967-L969) and in `treeWAS()` at [R/treeWAS.R#L887-L889](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L887-L889), where `x` is unused afterwards; those two copies are left untouched.)

## Fix

Commit [`60ec69465f1185db09240def0fad89c6578a9fa6`](https://github.com/MrTomRod/treeWAS/commit/60ec69465f1185db09240def0fad89c6578a9fa6) ("snp.sim: valid root-to-tips edge order").

Replace `x` in `snp.sim()` with `.edge.order.topdown(tree$edge)`, a topological root-to-tips traversal that releases available internal nodes lowest id first and keeps each node's edge rows in matrix order. Whenever every parent id is already smaller than its children's ids, `.edge.order.topdown()` returns the exact same vector `x` as before.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): on `master` 0 of 500 loci keep the substitution on `A` (all 500 show only `B`); on the PR branch 500 of 500 show both `A` and `B`.
* Regression safety on 50 random binary rooted trees without NAs and with a binary phenotype (`treeWAS(..., seed = 1)`): `terminal` results (scores, null scores, thresholds, p-values, significant sets) are `identical()` to `master` in 50 of 50 cases; with commit 2 (ambiguous ACCTRAN states) excluded, all three tests are `identical()` in 50 of 50 cases.
* `R CMD check --no-manual --no-build-vignettes` on the PR branch matches `master` identically (0 errors, 6 warnings, 3 notes; examples and vignette R code pass).

## Impact

Measured with the script above:

* Frequency of invalid parent-id ordering after `midpoint(unroot(rtree(n)))`: 92/200 (`n = 10`), 115/200 (`n = 30`), 134/200 (`n = 100`), versus 0/200 for rooted `rtree()`, `coalescent.tree.sim(100)`, and the bundled `tree`.
* On the 12-tip midpoint-rooted tree in part 1, 500 of 500 simulated loci lose the substitution on edge `A` on `master`, versus 0 of 500 with the fix.
