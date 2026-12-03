> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Question: `p.value.correct = "fdr"` gives a threshold at `max(abs(corr.sim))`, and the Bonferroni divisor uses `n.tests = 1` — intended?

*Kind: question (not in the PR branch; no commit proposed). Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

Two design questions in `get.sig.snps()`, both already flagged by comments in the source:

1. **`p.value.correct = "fdr"`:** The `fdr` branch computes p-values of the *null* scores against the null itself via `.get.p.vals(abs(corr.sim), corr.dat = NULL, fisher.test = TRUE)` — which returns the lower tail `ecdf(|sim|)(|sim|)` (close to `1` for large scores) — sorts them decreasingly, runs `p.adjust(method = "fdr", n = length(p.vals) * n.tests)`, takes `p.thresh <- quantile(p.fdr, 1 - p.value)`, and sets `thresh <- quantile(abs(corr.sim), probs = p.thresh)`. Because `p.fdr` is close to `1` across the upper tail, `p.thresh` evaluates to `1`, so `thresh` lands at `max(abs(corr.sim))` regardless of `p.value`, and the observed `corr.dat` is never used.
2. **Bonferroni divisor `n.tests`:** `p.value.correct = "bonf"` divides `p.value` by `length(corr.dat) * n.tests`, where `n.tests <- length(test)`. Because `treeWAS()` calls `get.sig.snps()` once per score with a single test name (`test = TEST[[t]]`), `n.tests` is always `1` (dividing by number of loci only, rather than `loci × number of scores` as described in issue #11).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `fdr`, `bonferroni`, `p.value`, `multiple testing`.

* #85 (closed): "Procedure used in FDR?" — identifies `p.adjust(method = "fdr")`; this note asks about what is passed to it.
* #11 (closed): "How does treeWAS perform the Bonferroni correction?" — describes the divisor as `n.SNPs * n.Scores` (3 by default).
* #5 (closed): describes the empirical count-based p-values.

## Reproducer

[`reproducers/13-question-fdr-and-bonferroni.R`](reproducers/13-question-fdr-and-bonferroni.R) (needs only `treeWAS`). Uses a synthetic null of 10 000 `|N(0, 1)|` scores and 1000 observed loci (10 with signal) to compare thresholds across `p.value.correct = FALSE`, `"bonf"`, and `"fdr"` and across `p.value = 0.5, 0.05, 0.001`, and checks the Bonferroni divisor against `1000` vs `1000 * 3`.

```r
suppressMessages(library(treeWAS))
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "\n")

set.seed(1)
corr.sim <- abs(rnorm(10000))
corr.dat <- abs(c(rnorm(990), rnorm(10, mean = 4)))
names(corr.dat) <- paste0("L", seq_along(corr.dat))
thr <- function(by, correct, p = 0.05) {
  r <- NULL
  invisible(capture.output(r <- get.sig.snps(corr.dat, corr.sim, snps.names = names(corr.dat), test = "terminal",
                                             p.value = p, p.value.correct = correct, p.value.by = by)))
  unname(r$sig.thresh)
}

cat("\nPart A — threshold for p.value = 0.05, p.value.by = 'count':\n")
cat("  p.value.correct = FALSE  :", round(thr("count", FALSE), 3), "  (= 95% quantile of the null)\n")
cat("  p.value.correct = 'bonf' :", round(thr("count", "bonf"), 3), "  (= 1 - 0.05/1000 quantile)\n")
cat("  p.value.correct = 'fdr'  :", round(thr("count", "fdr"), 3), "\n")
cat("  max(corr.sim)            :", round(max(corr.sim), 3), "\n")

cat("\n'fdr' threshold for p.value = 0.5, 0.05, 0.001:", round(sapply(c(0.5, 0.05, 0.001), function(p) thr("count", "fdr", p)), 3), "\n")
cat("'bonf' threshold for the same:                  ", round(sapply(c(0.5, 0.05, 0.001), function(p) thr("count", "bonf", p)), 3), "\n")

p <- sort(treeWAS:::.get.p.vals(abs(corr.sim), corr.dat = NULL, fisher.test = TRUE), decreasing = TRUE)
p.fdr <- p.adjust(p, method = "fdr", n = length(p) * 1)
cat("\nrange of null lower-tail p-values:", round(range(p), 4),
    "; quantile(p.fdr, 1 - 0.05) =", signif(quantile(p.fdr, 0.95), 6), "\n")

q <- function(prob) unname(quantile(corr.sim, probs = prob))
cat("\nPart B — Bonferroni divisor (p.value = 0.05, 1000 loci):\n")
cat("  get.sig.snps(test = 'terminal') :", round(thr("count", "bonf"), 3), "\n")
cat("  quantile(1 - 0.05/1000)         :", round(q(1 - 0.05 / 1000), 3), "\n")
cat("  quantile(1 - 0.05/(1000 * 3))   :", round(q(1 - 0.05 / 3000), 3), "  (loci x 3 scores)\n")
```

Output on `master` (`f44fe94`, identical on the PR branch since this code is unchanged):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 

Part A — threshold for p.value = 0.05, p.value.by = 'count':
  p.value.correct = FALSE  : 2.001   (= 95% quantile of the null)
  p.value.correct = 'bonf' : 3.741   (= 1 - 0.05/1000 quantile)
  p.value.correct = 'fdr'  : 3.81 
  max(corr.sim)            : 3.81 

'fdr' threshold for p.value = 0.5, 0.05, 0.001: 3.81 3.81 3.81 
'bonf' threshold for the same:                   3.451 3.741 3.809 

range of null lower-tail p-values: 1e-04 1 ; quantile(p.fdr, 1 - 0.05) = 1 

Part B — Bonferroni divisor (p.value = 0.05, 1000 loci):
  get.sig.snps(test = 'terminal') : 3.741 
  quantile(1 - 0.05/1000)         : 3.741 
  quantile(1 - 0.05/(1000 * 3))   : 3.787   (loci x 3 scores)
```

## Root cause

* `fdr` branch: [R/get.sig.snps.R#L391-L413](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/get.sig.snps.R#L391-L413) (source comment at L399: `CHECK--IS THIS THE CORRECT MT APPROACH FOR FDR???`) and `.get.p.vals()` at [R/get.sig.snps.R#L609-L631](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/get.sig.snps.R#L609-L631).
* Bonferroni divisor: [R/get.sig.snps.R#L359](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/get.sig.snps.R#L359) (`n.tests <- length(test)`), [L373](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/get.sig.snps.R#L373) (`p.value/(length(corr.dat)*n.tests)`), and caller in [R/treeWAS.R#L2118-L2125](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L2118-L2125) (`test = TEST[[t]]`, length 1).

## Proposal (not in PR)

No code change is proposed here because both are statistical design choices:
* For `fdr`: either apply Benjamini–Hochberg (`p.adjust(..., method = "BH")`) to per-locus empirical p-values of `corr.dat` against `corr.sim` (e.g. `(1 + #{|sim| >= |dat|}) / (n.sim + 1)`), or document the current behaviour.
* For Bonferroni: either pass the total number of scores (`length(TEST)`) into `get.sig.snps()` so the divisor matches issue #11 (`loci × n.scores`), or keep dividing by `length(corr.dat)` and document it.

## Verification

* Measured with the script above (R 4.5.2, treeWAS 1.0): identical on `master` and on the PR branch.

## Impact

Measured on the synthetic 10 000-null / 1000-locus example above: `fdr` returns `3.81` (`== max(corr.sim)`) for `p.value` of `0.5`, `0.05`, and `0.001` alike, whereas `bonf` moves from `3.451` to `3.741` to `3.809`. With `p.value = 0.05`, the Bonferroni threshold is `3.741` (divisor `1000`) versus `3.787` for divisor `3000` (`loci × 3`).
