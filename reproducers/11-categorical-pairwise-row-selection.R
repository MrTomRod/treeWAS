suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 80 individuals, 120 loci (8 associated); 3-level phenotype A/B/C
sim <- suppressWarnings(coalescent.sim(n.ind = 80, n.snps = 120, n.subs = 1, n.snps.assoc = 8, assoc.prob = 100,
                                       n.phen.subs = 10, plot = FALSE, seed = 21))
tree <- sim$tree; snps <- sim$snps; colnames(snps) <- seq_len(ncol(snps))
set.seed(2); phen <- ifelse(sim$phen == 2, "A", "B"); phen[sample(80, 20)] <- "C"; names(phen) <- names(sim$phen)

run <- function(test) {
  out <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    out <- treeWAS(snps, phen, tree, phen.type = "categorical", test = test, seed = 1,
                   plot.tree = FALSE, plot.manhattan = FALSE,
                   plot.null.dist = FALSE, plot.null.dist.pairs = FALSE)))))
  out
}

## 1. Default test order: c("terminal", "simultaneous", "subsequent")
##    Look at the pair B_A contingency columns: should have only A and B, not C!
o.def <- run(c("terminal", "simultaneous", "subsequent"))
d.def <- o.def$pairwise$pairwise.combined[["B_A"]]
cat("\n1. Default test order c('terminal','simultaneous','subsequent'), pair B_A, locus 3:\n")
print(d.def[1, c("SNP.locus", "terminal", "subsequent", grep("^G[01]P", colnames(d.def), value = TRUE))])

## 2. Reversed order: c("simultaneous", "terminal") -> simultaneous mutates r.toKeep before terminal runs
o.rev <- run(c("simultaneous", "terminal"))
d.rev <- o.rev$pairwise$pairwise.combined[["B_A"]]
cat("\n2. Reversed test order c('simultaneous','terminal'), pair B_A, locus 3:\n")
print(d.rev[1, c("SNP.locus", "terminal", grep("^G[01]P", colnames(d.rev), value = TRUE))])
cat("   terminal score identical regardless of test order? ",
    identical(d.def$terminal, d.rev$terminal), "\n")

## 3. test = "subsequent" alone vs together with "simultaneous"
o.sub <- run("subsequent")
d.sub <- o.sub$pairwise$pairwise.combined[["B_A"]]
cat("\n3. test = 'subsequent' alone, pair B_A, locus 3:\n")
print(d.sub[1, c("SNP.locus", "subsequent", grep("^G[01]P", colnames(d.sub), value = TRUE))])
cat("   subsequent score identical whether 'simultaneous' ran before it or not? ",
    isTRUE(all.equal(d.def$subsequent, d.sub$subsequent)), "\n")
