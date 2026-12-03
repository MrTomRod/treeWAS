suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## 1. An unrooted tree, midpoint-rooted as treeWAS() does.
##    After midpoint(), some internal node u has a smaller id than its parent p.
set.seed(2)
tr <- midpoint(unroot(rtree(12)))
e <- which(tr$edge[, 2] > Ntip(tr) & tr$edge[, 2] < tr$edge[, 1])
stopifnot(length(e) > 0)
A <- e[1]; u <- tr$edge[A, 2]
cat("\nedge", A, ": parent", tr$edge[A, 1], "-> child", u, "(child id < parent id)\n")

## Make exactly two edges (almost surely) mutate: A, and a tip edge B outside the clade below u
below <- function(node) Descendants(tr, node, type = "tips")[[1]]
B <- which(tr$edge[, 2] <= Ntip(tr) & !(tr$edge[, 2] %in% below(u)))[1]
tr$edge.length <- rep(1e-3, nrow(tr$edge)); tr$edge.length[c(A, B)] <- 1e3

## Expected tip pattern with substitutions on A and B: root state XOR (tips below A) XOR (tips below B);
## compare up to the unknown root state by normalising so the first tip is FALSE
tip.set <- function(edge.row) { v <- rep(FALSE, Ntip(tr)); v[below(tr$edge[edge.row, 2])] <- TRUE; v }
canon <- function(v) { if (v[1]) v <- !v; paste(as.integer(v), collapse = "") }
expected <- canon(xor(tip.set(A), tip.set(B)))
only.B   <- canon(tip.set(B))

sim <- snp.sim(n.snps = 500, n.subs = c(`2` = 1), tree = tr, seed = 1)
obs <- apply(sim$snps[tr$tip.label, ], 2, canon)
cat("loci (of 500) with tip pattern = substitutions on A and B :", sum(obs == expected), "\n")
cat("loci (of 500) with tip pattern = substitution on B only   :", sum(obs == only.B), "\n")

## 2. How common is an invalid parent-id order after midpoint()?
has.invalid <- function(tr) any(tr$edge[, 2] > Ntip(tr) & tr$edge[, 2] < tr$edge[, 1])
cat("\nfrequency of invalid parent-id order:\n")
set.seed(1)
for (n in c(10, 30, 100)) {
  inv.mid <- sum(replicate(200, has.invalid(midpoint(unroot(rtree(n))))))
  inv.rt  <- sum(replicate(200, has.invalid(rtree(n))))
  cat(sprintf("  n = %3d: unrooted + midpoint: %3d / 200;  rooted rtree(): %d / 200\n", n, inv.mid, inv.rt))
}
data(tree)
cat("  bundled tree (rooted:", is.rooted(tree), "): invalid:", has.invalid(tree),
    "; after unroot + midpoint:", has.invalid(midpoint(unroot(tree))), "\n")
cat("  coalescent.tree.sim(100): invalid:", has.invalid(coalescent.tree.sim(100, seed = 1)), "\n")
