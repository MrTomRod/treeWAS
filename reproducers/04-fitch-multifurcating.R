suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. Star tree (4 tips, 1 polytomy), single locus with tips 0, 0, 1, 1:
##    exact Fitch-Hartigan score of this tree is 2 (any binary resolution can score 1 or 2).
star <- read.tree(text = "(a:1,b:1,c:1,d:1);")
X.star <- matrix(c(0, 0, 1, 1), ncol = 1, dimnames = list(star$tip.label, "L1"))

cat("\nstar tree (0,0,1,1), exact score = 2:\n")
set.seed(123)
cat("  get.fitch.n.mts(), 8 calls after set.seed(123):",
    sapply(1:8, function(i) get.fitch.n.mts(X.star, star)), "\n")
cat("  get.fitch.n.mts() after set.seed(1), (2), (3): ",
    {set.seed(1); get.fitch.n.mts(X.star, star)},
    {set.seed(2); get.fitch.n.mts(X.star, star)},
    {set.seed(3); get.fitch.n.mts(X.star, star)}, "\n")
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(get.fitch.n.mts(X.star, star)); u2 <- runif(1)
cat("  runif(1) after set.seed(1): without call =", round(u1, 6), "| after call =", round(u2, 6), "\n")

## 2. Random 30-tip tree with polytomies, 200 random binary loci:
set.seed(42)
tr <- di2multi(rtree(30), tol = 0.3)
X <- matrix(rbinom(30 * 200, 1, 0.3), nrow = 30,
            dimnames = list(tr$tip.label, paste0("L", 1:200)))
d <- phyDat(X, type = "USER", levels = c(0, 1))
exact <- sankoff(tr, d, site = "site")[attr(d, "index")]
set.seed(1); c1 <- get.fitch.n.mts(X, tr)
set.seed(2); c2 <- get.fitch.n.mts(X, tr)
set.seed(3); c3 <- get.fitch.n.mts(X, tr)
cat("\n30-tip tree,", Nnode(tr), "internal nodes (is.binary:", is.binary(tr), "), 200 loci:\n")
cat("  loci differing from exact sankoff score (seeds 1, 2, 3):",
    sum(c1 != exact), sum(c2 != exact), sum(c3 != exact), "\n")
cat("  total substitution counts (exact =", sum(exact), "):       ",
    sum(c1), sum(c2), sum(c3), "\n")
cat("  calls identical across seeds 1..3:", identical(c1, c2) && identical(c2, c3), "\n")

## 3. Binary tree: unaffected
set.seed(7)
tb <- rtree(30)
Xb <- matrix(rbinom(30 * 200, 1, 0.3), nrow = 30,
             dimnames = list(tb$tip.label, paste0("L", 1:200)))
d.b <- phyDat(Xb, type = "USER", levels = c(0, 1))
cat("\nbinary 30-tip tree: get.fitch.n.mts == sankoff at all 200 loci:",
    all(get.fitch.n.mts(Xb, tb) == sankoff(tb, d.b, site = "site")[attr(d.b, "index")]), "\n")
