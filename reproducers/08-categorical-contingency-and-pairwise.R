suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 80 individuals, 120 loci (8 associated); 3-level phenotype; input order shuffled relative to tree$tip.label
sim <- suppressWarnings(coalescent.sim(n.ind = 80, n.snps = 120, n.subs = 1, n.snps.assoc = 8, assoc.prob = 100,
                                       n.phen.subs = 10, plot = FALSE, seed = 21))
tree <- sim$tree; snps <- sim$snps; colnames(snps) <- seq_len(ncol(snps))
set.seed(2); phen <- ifelse(sim$phen == 2, "A", "B"); phen[sample(80, 20)] <- "C"; names(phen) <- names(sim$phen)
set.seed(4); ord <- sample(80); snps <- snps[ord, ]; phen <- phen[ord]

run <- function(s, test = c("terminal", "simultaneous", "subsequent")) {
  out <- NULL
  st <- tryCatch({
    invisible(capture.output(suppressWarnings(suppressMessages(
      out <- treeWAS(s, phen, tree, phen.type = "categorical", test = test, seed = 1, plot.tree = FALSE,
                     plot.manhattan = FALSE, plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
    "ok"
  }, error = function(e) paste("Error:", conditionMessage(e)))
  cat("  status:", st, "\n"); out
}

## (a) Main contingency table (G0P/G1P columns) when input order != tree tip order
cat("\n(a) Main terminal sig.snps contingency counts for locus 3 (input order == tree order:",
    identical(rownames(snps), tree$tip.label), "):\n")
o.a <- run(snps)
tab <- o.a$terminal$sig.snps
print(tab[tab$SNP.locus == 3, -(1:3)])
cat("  true counts table(phen, genotype) for locus 3:\n")
print(table(phen = phen, genotype = snps[, "3"]))

## (b) Pairwise step with test = "terminal" only (no reconstruction)
cat("\n(b) Pairwise step with test = 'terminal' only:\n")
o.b <- run(snps, "terminal")
if (!is.null(o.b$pairwise$pairwise.combined[["B_A"]])) {
  d <- o.b$pairwise$pairwise.combined[["B_A"]]
  print(d[1:3, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d), value = TRUE))])
} else cat("  pairwise results: none\n")

## (c) Non-numeric locus names L1..L120
s2 <- snps; colnames(s2) <- paste0("L", seq_len(ncol(s2)))
cat("\n(c) Pairwise step with non-numeric locus names L1..L120:\n")
o.c <- run(s2)
if (!is.null(o.c$pairwise$pairwise.combined[["B_A"]])) {
  d <- o.c$pairwise$pairwise.combined[["B_A"]]
  print(d[1:3, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d), value = TRUE))])
} else cat("  pairwise results: none\n")

## (d) Numeric locus names that are a permutation of 1..120 (not column positions)
set.seed(9); s3 <- snps; colnames(s3) <- sample(ncol(s3))
cat("\n(d) Numeric locus names permuted relative to column positions:\n")
o.d <- run(s3)
cat("  significant loci (by name):             ", sort(as.numeric(o.d$treeWAS.combined$treeWAS.combined)), "\n")
cat("  column positions of significant loci:   ", sort(match(o.d$treeWAS.combined$treeWAS.combined, colnames(s3))), "\n")
cat("  SNP.locus reported in pairwise table:   ", sort(o.d$pairwise$pairwise.combined[[1]]$SNP.locus), "\n")
