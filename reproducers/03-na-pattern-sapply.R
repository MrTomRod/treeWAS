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
