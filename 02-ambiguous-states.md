> **Disclosure:** this report and the accompanying fix were written by an LLM.
> While working with LLMs on a related project, I came across a few small bugs in treeWAS.
> I am aware of the burden that LLM-generated contributions place on open-source maintainers,
> but I did not want to simply ignore the bugs, so I had the LLM prepare reproducers and fixes.

# Parsimony reconstruction of ambiguous nodes differs between real (numeric) and simulated (logical) loci and treats `{0,NA}` and `{1,NA}` asymmetrically

*Kind: bug fix. Based on `master` at [`f44fe94`](https://github.com/caitiecollins/treeWAS/commit/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5) (version 1.0).*

## Summary

`get.ancestral.pars()` (called by `asr(type = "parsimony")`) produces fractional values (`0.5`, `1/3`, ...) at internal nodes whose ACCTRAN state set is ambiguous.

1. **Real vs simulated inconsistency:** If the input matrix is logical, `get.ancestral.pars()` coerces the reconstruction with `as.logical()`, turning every non-zero fraction into `TRUE`. In `treeWAS()` the real SNP matrix is numeric (fractions are preserved), whereas the simulated SNP matrix returned by `snp.sim()` is logical (fractions become `TRUE`). Consequently, the null distributions for the simultaneous and subsequent scores are computed under a different reconstruction rule than the observed scores.
2. **Asymmetric missing-data rule:** Because `NA` is included as a third character state in the parsimony reconstruction and the node value is read directly from column 2 (the weight of state `1` across all three states), the state sets `{1, NA}`, `{0, NA}`, and `{0, 1, NA}` yield `0.5`, `0`, and `1/3` respectively — treating `0` and `1` asymmetrically in the presence of missing genotypes.
3. **Logical ML branch:** In `asr(type = "ML")`, when the input matrix is logical, the states are recoded via `as.numeric(as.factor(snps.rec)) - 1`, which maps the lowest observed level to `FALSE` regardless of its actual value (e.g. a logical matrix containing only `TRUE` and `NA` has every `TRUE` flipped to `FALSE` and every `NA` turned into `TRUE`).

## Related existing issues

Searched the issue tracker on 2026-12-03 for `ACCTRAN`, `logical`, `ambiguous`, `reconstruction`, `snps.sim.reconstruction`.

* #83 (closed): "Identical simultaneous/subsequent scores across all simulated sites while using the ML method" — about the ML path and a different cause.

No report of this behaviour in `get.ancestral.pars()` or the logical ML recoding.

## Reproducer

[`reproducers/02-ambiguous-states.R`](reproducers/02-ambiguous-states.R) (needs only `ape`, `phangorn`, and `treeWAS`). On the 4-tip tree `((a,b),(c,d))`, part 1 reconstructs four tip patterns once as numeric (like real SNPs) and once as logical (like simulated SNPs) and prints the root value; part 2 passes a logical matrix containing only `TRUE` and `NA` to `asr(type = "ML")`.

```r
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
```

Output on `master` (`f44fe94`):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

get.ancestral.pars() value at the root (state 1 weight):
        0011 11NANA 00NANA 01NANA
numeric  0.5    0.5      0  0.333
logical  1.0    1.0      0  1.000

asr(type = 'ML') on a logical matrix with only TRUE and NA:
Reconstructing non-binary genetic data matrix.
     L1    L2
a FALSE FALSE
b FALSE  TRUE
c  TRUE FALSE
d  TRUE  TRUE
5 FALSE FALSE
6 FALSE FALSE
7  TRUE  TRUE
```

Output on the PR branch (`fix/reference-fixes`, includes commit [`af848e46`](https://github.com/MrTomRod/treeWAS/commit/af848e461c2b854359d0cea942ba0c12c858bfcd)):

```
R version 4.5.2 (2025-10-31) | treeWAS 1.0 | phangorn 2.12.1 | ape 5.8.1 

get.ancestral.pars() value at the root (state 1 weight):
        0011 11NANA 00NANA 01NANA
numeric  0.5      1      0    0.5
logical  0.5      1      0    0.5

asr(type = 'ML') on a logical matrix with only TRUE and NA:
Reconstructing non-binary genetic data matrix.
    L1   L2
a TRUE TRUE
b TRUE   NA
c   NA TRUE
d   NA   NA
5 TRUE TRUE
6 TRUE TRUE
7   NA TRUE
```

## Root cause

* Logical coercion in `get.ancestral.pars()`: [R/reconstruct.R#L745-L751](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L745-L751) runs `as.logical(snps.rec)` whenever `is.logical(snps)` is true, turning `0.5` and `1/3` into `TRUE`. In `treeWAS()`, real SNPs are numeric ([R/treeWAS.R#L1982](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1982)) while `snps.sim` from `snp.sim()` is logical ([R/treeWAS.R#L1992](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/treeWAS.R#L1992)).
* Asymmetric `NA` handling: [R/reconstruct.R#L728-L742](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L728-L742) keeps `NA` as a third state, sets pure `{NA}` nodes to `NA`, and then extracts column 2 directly (`seq(2, ncol(snps.rec), length(snps.levels))`).
* ML logical branch: [R/reconstruct.R#L324-L326](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L324-L326) uses `as.numeric(as.factor(snps.rec)) - 1` instead of indexing `snps.levels[snps.rec]` as the numeric branch at [L332](https://github.com/caitiecollins/treeWAS/blob/f44fe94e394d955e5b68c3e68b4a82c5b105f1c5/R/reconstruct.R#L332) does.

## Fix

Commit [`af848e461c2b854359d0cea942ba0c12c858bfcd`](https://github.com/MrTomRod/treeWAS/commit/af848e461c2b854359d0cea942ba0c12c858bfcd) ("get.ancestral.pars: consistent treatment of ambiguous ACCTRAN states").

* Compute each node's value as the weight of state `1` among the non-missing states of its normalised ACCTRAN set: `foo[, 2] / (foo[, 1] + foo[, 2])`. Nodes whose set is `{NA}` are already `NA`; when no `NA` is present `foo[, 1] + foo[, 2] == 1`; observed tips stay unchanged.
* Convert logical input back to logical only when the reconstruction is hard (`all(snps.rec %in% c(0, 1, NA))`), so fractional ambiguous states are preserved identically for real and simulated loci.
* In `asr(type = "ML")`, decode logical input via `as.logical(snps.levels[snps.rec])`.

Judgement calls: ambiguous nodes remain fractional (`0.5`), matching what phangorn returns and what `treeWAS()` already did for real numeric loci; resolving ties to a hard state would require choosing a tie-break rule not specified in the code or paper. Keeping `NA` as a third state during the ACCTRAN pass itself (whereas `get.fitch.n.mts()` treats `NA` as ambiguity) is left untouched as a broader modelling decision.

## Verification

* Reproducer above (R 4.5.2, CRAN phangorn 2.12.1, ape 5.8.1): both `numeric` and `logical` inputs now give `0.5, 1, 0, 0.5` at the root, and `asr(type = "ML")` preserves `TRUE` and `NA` accurately.
* Regression safety across 50 random binary rooted trees without NAs and with a binary phenotype (`treeWAS(..., seed = 1)`):
  * `terminal`: 50/50 identical to `master`;
  * `simultaneous` and `subsequent` observed scores (`corr.dat`): 50/50 identical to `master` (no NAs, numeric input);
  * `simultaneous` full (including null): 42/50 identical; `subsequent` full (including null): 7/50 identical (in all 50 datasets `snps.sim.rec` had at least one ambiguous internal node, and 0 datasets differed without ambiguous nodes in `snps.sim.rec`);
  * significant locus sets across all three tests: 50/50 identical;
  * with this commit excluded from the PR branch, 50/50 datasets are completely `identical()` to `master`.

## Impact

Measured on the bundled example dataset (`data(snps); data(phen); data(tree); snps.bin <- get.binary.snps(snps); treeWAS(snps.bin, phen, tree, seed = 1)`), comparing `master` (`f44fe94`) vs the PR branch (R 4.5.2, phangorn 2.12.1, ape 5.8.1):

| test | real loci changed (> 1e-12) | max real change | null scores changed (> 1e-12) | threshold | significant loci |
|---|---|---|---|---|---|
| `terminal` | 0 / 9230 | 0.0000 | 0 / 92300 | 0.5800 → 0.5800 | 10 → 10 (identical set) |
| `simultaneous` | 189 / 9230 | 1.0000 | 20 / 92300 | 3.0000 → 3.0000 | 10 → 10 (identical set) |
| `subsequent` | 209 / 9230 (221 exact) | 0.0404 | 151 / 92300 (514 exact) | 0.6379 → 0.6379 | 10 → 10 (identical set) |

(The 12 additional real and 363 additional null entries that differ at `<= 1e-12` in `subsequent` are ~1e-16 floating-point rounding differences from dividing by `foo[, 1] + foo[, 2]`.)
