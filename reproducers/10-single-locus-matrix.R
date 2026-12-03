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
