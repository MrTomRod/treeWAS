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
