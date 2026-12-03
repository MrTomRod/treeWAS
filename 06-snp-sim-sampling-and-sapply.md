> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# `snp.sim()`: per-site edge sampling when `max(n.mts) > l.edge`, collapsed repeated hits, and `sapply()` matrix simplification

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

Two bugs share the edge-sampling and edge-to-locus inversion block of `snp.sim()`:

1. **Loci needing more substitutions than the tree has edges (`max(n.mts) > l.edge`, reachable with a user-supplied `n.subs`):**
   * The `for (e in 1:length(n.mts))` loop re-initialises `snps.loci <- list()` and rebinds `snps.loci <- t(do.call(rbind, snps.loci))` *inside* the loop, so only the draw for the last locus survives the first pass (assigned to locus 1) and all other loci end up in the redraw loop.
   * In the redraw loop, `if (max(n.mts[toRepeat]) > length(tree$edge.length))` switches to `replace = TRUE` for *every* redrawn locus rather than only those exceeding `l.edge`.
   * Representing each locus's hits as a logical edge vector (`replace(null.vect, sample(..., replace = TRUE), TRUE)`) collapses repeated hits on the same edge to a single `TRUE`, so the subsequent "repeaters" code that flips a state once per hit can never execute.
2. **`sapply()` simplification when every edge is hit by the same number `h > 1` of loci:**
   * `snps.loci <- sapply(1:nrow(snps.loci), function(e) which(snps.loci[e, ] == TRUE))` returns an `h × n.edges` *matrix* instead of a list whenever all edges have equal hit counts `h > 1` (e.g. tiny trees or a small redraw batch). The subsequent `lapply(snps.loci, unique)` and `snps.loci.unique[[i]]` then index the flattened matrix elements column-major, assigning substitutions to the wrong edges.

Both are fixed in one commit by sampling edges per site into an explicit list and inverting with `split()`.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `snp.sim`, `n.subs`, `sapply`, `too few positive probabilities`.

* #54 (closed): `sample(prob = )` error with zero-length edges — a different problem.

No existing report of these bugs.

## Reproducer

[`reproducers/06-snp-sim-sampling-and-sapply.R`](reproducers/06-snp-sim-sampling-and-sapply.R) (needs only `ape`, `phangorn`, and `treeWAS`). Part 1 compares the frequencies of the 7 possible polymorphic tip patterns (up to root state) on a 4-tip, 6-edge tree with `k = 8` substitutions (`> 6` edges, `N = 20000`) against an independent specification (8 edges drawn with replacement, parity flip per edge, redraw monomorphic loci). Part 2 isolates the `sapply()` simplification on a 2-tip tree (2 edges, 4 loci) and shows `snp.sim()` on the same tree at `seed = 1`.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## Part 1: loci needing more substitutions than edges (k = 8 > 6 edges on a 4-tip tree)
tr <- read.tree(text = "((t1:1,t2:1):1,(t3:1,t4:1):1);")
l.edge <- nrow(tr$edge); k <- 8; N <- 20000

below <- Descendants(tr, tr$edge[, 2], type = "tips")
canon <- function(v) { if (v[1]) v <- !v; paste(as.integer(v), collapse = "") }
spec <- function() {
  repeat {
    hits <- tabulate(sample(l.edge, k, replace = TRUE), nbins = l.edge)
    v <- rep(FALSE, 4)
    for (e in which(hits %% 2 == 1)) v[below[[e]]] <- !v[below[[e]]]
    if (length(unique(v)) > 1) return(canon(v))
  }
}
set.seed(1); p.spec <- table(replicate(N, spec()))

sim <- snp.sim(n.snps = N, n.subs = setNames(1, as.character(k)), tree = tr, seed = 1)$snps[tr$tip.label, ]
p.sim <- table(apply(sim, 2, canon))

tab <- rbind(spec = p.spec / N, snp.sim = p.sim[names(p.spec)] / N)
cat("\nPart 1 (k = 8 substitutions > 6 edges, N = 20000):\n")
print(round(tab, 3))
cat("total variation distance snp.sim vs spec:", round(sum(abs(tab[1, ] - tab[2, ])) / 2, 3),
    "(~0.01 expected by sampling noise)\n")

## Part 2: sapply() matrix simplification when every edge is hit by the same number (> 1) of loci
cat("\nPart 2 (sapply simplification on a 2-tip tree, 2 edges, 4 loci with 1 substitution each):\n")
null.vect <- rep(FALSE, 2)
show.sapply <- function(hits) {
  m <- sapply(hits, function(e) replace(null.vect, e, TRUE))
  out <- sapply(1:nrow(m), function(e) which(m[e, ] == TRUE))
  cat("  hits =", paste(hits, collapse = " "), "-> class:", class(out)[1], "\n")
}
show.sapply(c(1, 2, 2, 1))
show.sapply(c(1, 2, 2, 2))

tr2 <- read.tree(text = "(t1:1,t2:1);")
s1 <- snp.sim(n.snps = 4, n.subs = c(`1` = 4), tree = tr2, seed = 1)$snps
cat("  snp.sim() on 2-tip tree (4 loci, seed = 1):\n")
print(s1)
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Part 1 (k = 8 substitutions > 6 edges, N = 20000):
         0001  0010  0011  0100  0101  0110  0111
spec    0.140 0.145 0.144 0.143 0.139 0.144 0.144
snp.sim 0.153 0.156 0.239 0.157 0.076 0.072 0.147
total variation distance snp.sim vs spec: 0.135 (~0.01 expected by sampling noise)

Part 2 (sapply simplification on a 2-tip tree, 2 edges, 4 loci with 1 substitution each):
  hits = 1 2 2 1 -> class: matrix 
  hits = 1 2 2 2 -> class: list 
  snp.sim() on 2-tip tree (4 loci, seed = 1):
       1     2     3     4
t1  TRUE  TRUE FALSE  TRUE
t2 FALSE FALSE  TRUE FALSE
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`d766b35d`](https://github.com/MrTomRod/treeWAS/commit/d766b35d036e32880d9813be87dbb38c13acca8c)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

Part 1 (k = 8 substitutions > 6 edges, N = 20000):
         0001  0010  0011  0100  0101  0110  0111
spec    0.140 0.145 0.144 0.143 0.139 0.144 0.144
snp.sim 0.145 0.142 0.141 0.142 0.142 0.142 0.147
total variation distance snp.sim vs spec: 0.01 (~0.01 expected by sampling noise)

Part 2 (sapply simplification on a 2-tip tree, 2 edges, 4 loci with 1 substitution each):
  hits = 1 2 2 1 -> class: matrix 
  hits = 1 2 2 2 -> class: list 
  snp.sim() on 2-tip tree (4 loci, seed = 1):
       1     2     3     4
t1  TRUE FALSE FALSE FALSE
t2 FALSE  TRUE  TRUE  TRUE
```

## Root cause

* [R/snp.sim.R#L280-L293](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L280-L293): `snps.loci <- list()` and `snps.loci <- t(do.call(rbind, snps.loci))` inside the `for (e in 1:length(n.mts))` loop overwrite previous loci; `replace(null.vect, ..., TRUE)` collapses repeated edge hits.
* [R/snp.sim.R#L442-L453](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L442-L453): redraw loop applies `replace = TRUE` to all redrawn sites if any single site has `n.mts > l.edge`.
* [R/snp.sim.R#L311-L312](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L311-L312) and [L473-L474](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/snp.sim.R#L473-L474): `sapply()` simplifies to a matrix whenever every edge has the same hit count `> 1`.

## Fix

Commit [`d766b35d036e32880d9813be87dbb38c13acca8c`](https://github.com/MrTomRod/treeWAS/commit/d766b35d036e32880d9813be87dbb38c13acca8c) ("snp.sim: sample edges per site; repeated hits flip repeatedly; no sapply shape changes").

Replace both sampling/inversion/flipping blocks in `snp.sim()` with three small helpers:
* `.sim.draw.edges(n.mts, l.edge, edge.length)`: draws `n.mts[e]` edges per site with `replace = (n.mts[e] > l.edge)`, in the exact same random-number draw order as before wherever the old code was valid.
* `.sim.edge.loci(draws, l.edge)`: builds an explicit list of length `l.edge` via `split(..., factor(..., levels = 1:l.edge))` (never simplifies to a matrix).
* `.flip.sites(hits)`: returns sites hit an odd number of times on the edge (parity flip, matching the intent of the existing never-reached "repeaters" code).

Judgement call: an edge hit `h` times flips the binary state `h` times (parity), matching what the existing "repeaters" loop in `snp.sim.R` was written to do.

## Verification

* Part 1 (`k = 8 > 6` edges, `N = 20000`, R 4.5.2, CRAN phangorn 2.12.1): total variation distance from the independent specification drops from `0.135` (`master`) to `0.010` (PR branch, matching sampling noise).
* Part 2 (2-tip tree, 4 loci, 200 seeds): `snp.sim()` output differs between `master` and the PR branch in **72 / 200** seeds (those where both edges receive 2 hits and `sapply()` simplifies to a matrix).
* Regression safety: on 50 random binary rooted trees without NAs and with `n.subs = NULL` (`treeWAS(..., seed = 1)`), `terminal` null distributions are `identical()` to `master` in **50 / 50** datasets, confirming the RNG draw order is unchanged whenever the old code was valid.

## Impact

Measured with the script above: for `k = 8` substitutions on a 6-edge tree, `master` produces pattern `0011` at 23.9% instead of 14.4% and `0101`/`0110` at 7.6%/7.2% instead of 14.2% (TVD `0.135` vs `0.010`). On a 2-tip tree with 4 loci, 72 of 200 seeds change. Both conditions are uncommon in standard analyses (`max(n.mts) > l.edge` requires a user-supplied `n.subs`; equal per-edge counts > 1 occur mainly on tiny trees or tiny redraw batches).
