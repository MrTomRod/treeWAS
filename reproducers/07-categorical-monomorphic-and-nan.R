suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. Monomorphic locus in a categorical analysis
sim <- suppressWarnings(coalescent.sim(n.ind = 40, n.snps = 30, n.subs = 1, n.snps.assoc = 2, assoc.prob = 100,
                                       n.phen.subs = 8, plot = FALSE, seed = 5))
snps <- sim$snps; colnames(snps) <- paste0("L", seq_len(ncol(snps)))
set.seed(1); phen <- sample(c("red", "green", "blue"), 40, replace = TRUE); names(phen) <- rownames(snps)

run <- function(s) tryCatch({
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(s, phen, sim$tree, phen.type = "categorical", test = "terminal", seed = 1,
                   plot.tree = FALSE, plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  paste0("ok: terminal threshold ", round(out$terminal$sig.thresh, 3),
         ", score of last locus ", round(tail(out$terminal$corr.dat, 1), 3))
}, error = function(e) paste("Error:", conditionMessage(e)))

cat("\n1. Categorical analysis with and without a constant (all-0) locus:\n")
cat("  no constant locus:          ", run(snps), "\n")
cat("  one all-0 locus appended:   ", run(cbind(snps, const = 0)), "\n")

## 2. NaN null scores passed to get.sig.snps()
set.seed(1); corr.sim <- abs(rnorm(200)); corr.sim[c(5, 77)] <- NaN
corr.dat <- c(a = 0.5, b = 3, c = 0.1)
r <- tryCatch({
  out <- NULL
  invisible(capture.output(
    out <- get.sig.snps(corr.dat, corr.sim, snps.names = names(corr.dat), test = "terminal",
                        p.value = 0.05, p.value.correct = FALSE, p.value.by = "count")))
  paste("ok: threshold", round(out$sig.thresh, 3), "| length(corr.sim) returned:", length(out$corr.sim))
}, error = function(e) paste("Error:", conditionMessage(e)))
cat("\n2. get.sig.snps() with 2 NaN among 200 null scores:\n  ", r, "\n")
