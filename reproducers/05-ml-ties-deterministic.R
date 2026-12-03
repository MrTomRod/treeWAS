suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

tree <- read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
phen <- c(a = 0, b = 0, c = 1, d = 1)

## 1. Discrete ML ancestral reconstruction of a tied root (posterior is 0.5 / 0.5)
rec <- function() suppressMessages(asr(var = phen, tree = tree, type = "ML", method = "discrete"))
cat("\nroot state of the phenotype, set.seed(1..8) before asr(type = 'ML'):\n")
print(sapply(1:8, function(s) { set.seed(s); r <- rec(); unname(r[length(r) - 2]) }))

cat("\nfull reconstruction (tips a-d, then internal nodes) for set.seed(1) and set.seed(4):\n")
set.seed(1); print(rec())
set.seed(4); print(rec())

## 2. RNG consumption check
set.seed(1); u1 <- runif(1)
set.seed(1); invisible(rec()); u2 <- runif(1)
cat("\nrunif(1) after set.seed(1): without asr() =", round(u1, 6), "| after asr() =", round(u2, 6), "\n")
