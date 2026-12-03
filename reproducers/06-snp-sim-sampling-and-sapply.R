suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

## Part 1: loci needing more substitutions than edges (k = 8 > 6 edges on a 4-tip tree)
tr <- read.tree(text = "((t1:1,t2:1):1,(t3:1,t4:1):1);")
l.edge <- nrow(tr$edge); k <- 8; N <- 20000

below <- Descendants(tr, tr$edge[, 2], type = "tips")
canon <- function(v) { if (v[1]) v <- !v; paste(as.integer(v), collapse = "") }
spec <- function() {
  repeat {
    hits <- tabulate(sample(l.edge, k, replace = TRUE), nbins = l.edge)
    v <- rep(FALSE, 4)
    for (e in which(hits %% 2 == 1)) v[below[[e]]] <- !v[below[[e]]]
    if (length(unique(v)) > 1) return(canon(v))
  }
}
set.seed(1); p.spec <- table(replicate(N, spec()))

sim <- snp.sim(n.snps = N, n.subs = setNames(1, as.character(k)), tree = tr, seed = 1)$snps[tr$tip.label, ]
p.sim <- table(apply(sim, 2, canon))

tab <- rbind(spec = p.spec / N, snp.sim = p.sim[names(p.spec)] / N)
cat("\nPart 1 (k = 8 substitutions > 6 edges, N = 20000):\n")
print(round(tab, 3))
cat("total variation distance snp.sim vs spec:", round(sum(abs(tab[1, ] - tab[2, ])) / 2, 3),
    "(~0.01 expected by sampling noise)\n")

## Part 2: sapply() matrix simplification when every edge is hit by the same number (> 1) of loci
cat("\nPart 2 (sapply simplification on a 2-tip tree, 2 edges, 4 loci with 1 substitution each):\n")
null.vect <- rep(FALSE, 2)
show.sapply <- function(hits) {
  m <- sapply(hits, function(e) replace(null.vect, e, TRUE))
  out <- sapply(1:nrow(m), function(e) which(m[e, ] == TRUE))
  cat("  hits =", paste(hits, collapse = " "), "-> class:", class(out)[1], "\n")
}
show.sapply(c(1, 2, 2, 1))
show.sapply(c(1, 2, 2, 2))

tr2 <- read.tree(text = "(t1:1,t2:1);")
s1 <- snp.sim(n.snps = 4, n.subs = c(`1` = 4), tree = tr2, seed = 1)$snps
cat("  snp.sim() on 2-tip tree (4 loci, seed = 1):\n")
print(s1)
