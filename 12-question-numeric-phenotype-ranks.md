> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Question: are multi-level numeric (continuous/discrete) phenotypes meant to be analysed as dense ranks?

*Kind: question (not in the PR branch; ready commit available on branch `reference-fixes`). Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

`treeWAS()` starts with `phen <- as.factor(phen)`, so the later `if (!is.numeric(phen))` block for phenotypes with more than two levels is always entered. Inside it, a numeric phenotype is first converted back to its numeric values via `as.numeric(as.character(phen))`, but the immediately following line `phen <- as.numeric(as.factor(phen))` sits *outside* the `else` branch and overwrites it unconditionally. As a result, every continuous or multi-level discrete numeric phenotype is reconstructed and tested as **dense ranks of its distinct values** (ties share one rank; spacings between values are discarded).

On the other hand, the vignette (`vignettes/treeWAS_vignette.Rmd`) and bundled data (`phen.cont` vs `phen.cont.rank`) present rank transformation as an explicit user choice ("Consider replacing the phenotype with the ranks thereof", "If you choose not to transform the phenotype by rank…"). Because changing this alters results for every continuous phenotype, this is **not** included in the PR and is raised here as a question.

## Related existing issues

Searched the issue tracker on 2026-12-03 for `rank`, `continuous`, `as.factor`.

* #9 (closed, "Phenotypes: NAs, continuous vs. discrete reconstructions, continuous vs. rank"): discusses whether to rank-transform a continuous phenotype as a choice made by the user.
* #88 (open): interpretation of continuous phenotypes (not about ranks).

## Reproducer

[`reproducers/12-question-numeric-phenotype-ranks.R`](reproducers/12-question-numeric-phenotype-ranks.R) (needs only `ape`, `phangorn`, and `treeWAS`). Runs `treeWAS()` on a skewed continuous phenotype (`exp(1.5 * rnorm + binary)`) and compares `out$dat$phen`, scores, and thresholds against passing `rank(phen, ties.method = "average")`.

```r
suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

sim <- suppressWarnings(coalescent.sim(n.ind = 60, n.snps = 200, n.subs = 1, n.snps.assoc = 4, assoc.prob = 100,
                                       n.phen.subs = 8, plot = FALSE, seed = 3))
set.seed(5)
phen <- exp(1.5 * rnorm(60) + (sim$phen - 1)); names(phen) <- names(sim$phen)
cat("\nfirst five input values:", round(phen[1:5], 3), "\n")

run <- function(ph) {
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(sim$snps, ph, sim$tree, seed = 1, plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  out
}
o <- run(phen)
cat("first five values used by treeWAS (out$dat$phen):", unname(o$dat$phen[1:5]), "\n")
cat("identical to as.numeric(as.factor(phen)) (dense ranks)?",
    isTRUE(all.equal(unname(o$dat$phen), as.numeric(as.factor(phen))[match(names(o$dat$phen), names(phen))])), "\n")

o.rank <- run(rank(phen, ties.method = "average"))
cat("\nsignificance thresholds (terminal, simultaneous, subsequent):\n")
cat("  phen as given:            ", round(c(o$terminal$sig.thresh, o$simultaneous$sig.thresh, o$subsequent$sig.thresh), 4), "\n")
cat("  phen replaced by ranks:   ", round(c(o.rank$terminal$sig.thresh, o.rank$simultaneous$sig.thresh, o.rank$subsequent$sig.thresh), 4), "\n")
cat("scores identical for given and ranked phen:",
    identical(o$terminal$corr.dat, o.rank$terminal$corr.dat),
    identical(o$simultaneous$corr.dat, o.rank$simultaneous$corr.dat), "\n")
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

first five input values: 0.77 7.977 0.413 1.111 13.029 
first five values used by treeWAS (out$dat$phen): 14 45 9 23 51 
identical to as.numeric(as.factor(phen)) (dense ranks)? TRUE 

significance thresholds (terminal, simultaneous, subsequent):
  phen as given:             0.1448 0.7726 0.1436 
  phen replaced by ranks:    0.1448 0.7726 0.1436 
scores identical for given and ranked phen: TRUE TRUE 
```

Output with only commit [`03d2b919`](https://github.com/MrTomRod/treeWAS/commit/03d2b919ead1cc88b6c88c75837d63e3bd088a00) applied on top of `master`:

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

first five input values: 0.77 7.977 0.413 1.111 13.029 
first five values used by treeWAS (out$dat$phen): 0.7700628 7.976813 0.4134421 1.110948 13.02879 
identical to as.numeric(as.factor(phen)) (dense ranks)? FALSE 

significance thresholds (terminal, simultaneous, subsequent):
  phen as given:             0.8228 0.4703 0.8172 
  phen replaced by ranks:    0.1448 0.7726 0.1436 
scores identical for given and ranked phen: FALSE FALSE 
```

## Root cause

[R/treeWAS.R#L829-L830](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L829-L830) and [R/treeWAS.R#L1218-L1229](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1218-L1229):

```r
phen.input <- phen
phen <- as.factor(phen)
...
if(!is.numeric(phen)){
    if(Hmisc::all.is.numeric(phen)){
      phen <- as.numeric(as.character(phen))
    }else{
      phen.type <- "categorical"
      warning("phen has more than 2 levels but is not numeric.
         Setting phen.type to 'categorical'.")
    }
  phen <- as.numeric(as.factor(phen))
}
```

The binary branch immediately above ([R/treeWAS.R#L1201-L1207](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1201-L1207)) places `phen <- as.numeric(as.factor(phen))` *inside* the `else` branch.

## Proposed fix (not in PR)

Ready commit [`03d2b919ead1cc88b6c88c75837d63e3bd088a00`](https://github.com/MrTomRod/treeWAS/commit/03d2b919ead1cc88b6c88c75837d63e3bd088a00) on branch `reference-fixes` moves `phen <- as.numeric(as.factor(phen))` inside the `else` branch so numeric phenotypes retain their values as given.

## Verification

* Measured with the script above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): on `master`, `out$dat$phen` equals `as.numeric(as.factor(phen))` and thresholds/scores for the raw continuous phenotype are identical to those for `rank(phen, ties.method = "average")`; with commit `03d2b919` applied on top of `master`, `out$dat$phen` preserves the input values while passing `rank(phen, ties.method = "average")` reproduces `master`'s exact thresholds (`0.1448`, `0.7726`, `0.1436`).

## Impact

Measured on the simulated 60-individual, 200-locus skewed continuous phenotype above: thresholds are `0.1448 / 0.7726 / 0.1436` (ranks, `master`) versus `0.8228 / 0.4703 / 0.8172` (raw values, commit `03d2b919`). Because this changes default results for all continuous phenotypes, I am asking first whether keeping the numeric values (or adding an explicit argument) is preferred.
