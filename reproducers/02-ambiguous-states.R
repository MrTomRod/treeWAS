suppressMessages({library(ape); library(phangorn); library(treeWAS)})
cat(R.version.string, "| treeWAS", as.character(packageVersion("treeWAS")), "| phangorn",
    as.character(packageVersion("phangorn")), "| ape", as.character(packageVersion("ape")), "\n")

tree <- read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")

## 1. Parsimony reconstruction (ACCTRAN) of ambiguous states: numeric (real SNPs) vs logical (simulated SNPs)
##    and symmetric treatment of {1, NA} vs {0, NA}
num <- cbind(`0011` = c(0, 0, 1, 1), `11NANA` = c(1, 1, NA, NA),
             `00NANA` = c(0, 0, NA, NA), `01NANA` = c(0, 1, NA, NA))
rownames(num) <- tree$tip.label
lgl <- num == 1

root <- function(x) suppressWarnings(get.ancestral.pars(x, tree))[5, ]
out <- rbind(numeric = root(num), logical = root(lgl))
colnames(out) <- colnames(num)
cat("\nget.ancestral.pars() value at the root (state 1 weight):\n")
print(round(out, 3))

## 2. ML reconstruction with logical input where only TRUE and NA occur
lgl.tna <- cbind(L1 = c(TRUE, TRUE, NA, NA), L2 = c(TRUE, NA, TRUE, NA))
rownames(lgl.tna) <- tree$tip.label
cat("\nasr(type = 'ML') on a logical matrix with only TRUE and NA:\n")
print(suppressWarnings(suppressMessages(asr(lgl.tna, tree, type = "ML", method = "discrete"))))
