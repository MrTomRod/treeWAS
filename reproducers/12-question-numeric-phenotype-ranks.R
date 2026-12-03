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
