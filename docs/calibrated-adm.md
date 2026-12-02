A calibrated admixture-mapping scan with ADMIT and GENESIS
================

## What this vignette covers

An admixture-mapping (ADM) scan tests, at each position of the genome,
whether the local ancestry of a chromosomal segment is associated with a
trait. Two decisions come before the scan: whom to include and what to
adjust for. ADMIT sets both from measurement, and this vignette goes
through a complete scan:

| Step | Question                                             | Function                         |
|------|------------------------------------------------------|----------------------------------|
| 1    | Whom to include                                      | `adm_threshold()`                |
| 2    | What to adjust for                                   | `adm_loco()`, `adm_covariates()` |
| 3    | Relatedness                                          | `fitNullModel()` of GENESIS      |
| 4    | Test at each window                                  | `adm_test()`                     |
| 5    | Genome-wide threshold                                | STEAM, or permutation            |
| 6    | Is the cohort within the tested range of confounding | `adm_confounding()`              |

ADMIT does not infer local ancestry, fit a mixed model or read genotype
files. It takes matrices that the user already has and returns the
pieces that are easy to get wrong.

## A small simulated cohort

The example uses a simulated cohort, so that the vignette runs anywhere.
It has 1,500 individuals, three ancestries (African, South Asian and
European) and 22 chromosomes with 15 windows each. One third of the
individuals are admixed, and the rest carry almost no African ancestry,
as in a biobank of mostly European ancestry.

``` r
set.seed(2026)
n <- 1500; anc <- c("AFR", "SAS", "EUR"); n_chr <- 22; n_win <- 15
qA <- c(rbeta(500, 1.2, 2.5), abs(rnorm(1000, 0, 0.002)))      # global African share
qS <- runif(n, 0, 0.06) * (1 - qA)                             # a little South Asian ancestry
prob <- cbind(qA, qS, 1 - qA - qS)

# local ancestry: two haplotypes per individual, ancestry redrawn at a switch
draw <- function() apply(prob, 1, function(p) sample(3, 1, prob = p))
hap <- function() { h <- matrix(0L, n, n_win); h[, 1] <- draw()
  for (w in 2:n_win) { s <- runif(n) < 0.15; h[, w] <- ifelse(s, draw(), h[, w - 1]) }
  h }
LA <- lapply(seq_len(n_chr), function(j) { h1 <- hap(); h2 <- hap()
  setNames(lapply(1:3, function(a) (h1 == a) + (h2 == a)), anc) })   # dosage 0, 1 or 2
```

`LA[[j]][["AFR"]]` is the matrix of African local ancestry dosages on
chromosome `j`, with one row per individual and one column per window.
In real data these matrices come from the output of the local ancestry
software.

The trait has an effect of African local ancestry at one window
(chromosome 5, window 8). It also follows global African ancestry along
a curve, which stands for the environmental and genetic differences that
travel with ancestry and that the scan must not mistake for a local
effect.

``` r
age <- rnorm(n, 55, 8); sex <- factor(sample(c("F", "M"), n, replace = TRUE))
y <- 0.35 * LA[[5]][["AFR"]][, 8] + 1.0 * qA + 1.5 * qA^2 + 0.02 * age + rnorm(n)
```

## Step 1. Whom to include

The estimated global share of an ancestry is the genome-wide mean of its
local ancestry. `adm_loco()` takes the shares of each chromosome and
returns the whole-genome shares together with the shares computed
without each chromosome, which step 2 needs.

``` r
q_chr <- lapply(LA, function(ch) sapply(ch, function(m) rowMeans(m) / 2))
g <- adm_loco(q_chr)        # weights: GRCh38 chromosome lengths
head(round(g$q, 3), 3)
#>        AFR   SAS   EUR
#> [1,] 0.526 0.000 0.474
#> [2,] 0.037 0.028 0.936
#> [3,] 0.311 0.011 0.678
```

`adm_threshold()` then returns the inclusion threshold that retains the
most information, given the reliability curve of the local ancestry
software. Here we use the curve shipped for African ancestry called with
RFMix; see the vignette “Choosing the inclusion window” for the choice
and the calibration of a curve.

``` r
thr <- adm_threshold(g$q[, "AFR"], curve = "AFR")
thr$detection[, c("cut", "n", "eff", "R")]
#>            cut   n       eff         R
#> 26 0.001875063 627 0.9501931 0.9706566
```

## Step 2. What to adjust for

`adm_covariates()` builds the covariates for each tested chromosome. It
takes the user’s own covariates (`base`), the principal components and
the object from `adm_loco()`, and applies the inclusion threshold of
step 1.

``` r
# principal components of the cohort (here from the local ancestry itself, for brevity)
G <- do.call(cbind, lapply(LA, function(ch) cbind(ch$AFR, ch$SAS)))
pcs <- prcomp(G, center = TRUE)$x[, 1:5]

cov <- adm_covariates(g, focal = "AFR", reference = "EUR",
                      base = data.frame(age = age, sex = sex),
                      pcs = pcs, cut = thr)
cov
#> Covariates of an admixture-mapping scan  [model 5]
#> 
#>   tested ancestry      AFR   (reference: EUR)
#>   individuals          627 of 1,500
#>   chromosomes          22 matrices, 13 columns each (rank 13)
#>   global ancestry      computed without the chromosome under test
#> 
#>   terms beyond the user's covariates and principal components
#>     1  linear global share of the tested ancestry
#>     2  its square and cube
#>     3  indicators of individuals of almost one ancestry
#>     4  global shares of the other ancestries
#>     5  local ancestry of the other ancestries at the tested window
#> 
#>   indicators (share > 0.98): EUR (36)
#> 
#>   add at every window  local ancestry of SAS  (see adm_test())
```

Three properties of the result matter:

-   **One matrix per chromosome.** `cov$X[["5"]]` is used for every
    window of chromosome 5. Its global ancestry terms were computed
    without chromosome 5. Global ancestry computed from the whole genome
    contains the chromosome under test, and adjusting for it removes
    part of the signal.
-   **Principal components are orthogonalised.** The leading components
    are close to linear functions of global ancestry. They enter after
    the other covariates have been regressed out of them (columns
    `rPC1`, …).
-   **`cov$local` lists what must be added at each window**: the local
    ancestry of the other ancestries. It changes from window to window,
    so it is passed to `adm_test()` in step 4.

`cov$include` holds the indices of the included individuals. Every
matrix passed on from here is subset with it.

``` r
keep <- cov$include
length(keep)
#> [1] 627
```

## Step 3. Relatedness: the null model of GENESIS

In a cohort with relatives, the trait values of different individuals
are correlated. GENESIS estimates this correlation from a genetic
relationship matrix in a null model without local ancestry, fitted once
for each trait. ADMIT provides the covariates of that model in
`cov$X_null`. What the scan needs from the fit is one matrix,
`cholSigmaInv`, which transforms the variables so that ordinary least
squares applies.

``` r
library(GENESIS); library(GWASTools)

ids <- sample_id[keep]                               # identifiers of the included individuals
Z   <- as.data.frame(cov$X_null[, -1])               # covariates of the null model, no intercept
names(Z) <- make.names(names(Z))
dat <- data.frame(scanID = ids, y = y[keep], Z)

K <- grm[ids, ids]                                   # (sparse) genetic relationship matrix
nm <- fitNullModel(ScanAnnotationDataFrame(dat), outcome = "y",
                   covars = names(Z), cov.mat = K, verbose = FALSE)
C <- nm$cholSigmaInv                                 # passed to adm_test() as `transform`
```

The function `admixMap()` of GENESIS is not used. It takes one null
model, whose covariates are the same for the whole genome, and tests all
ancestries jointly. The model here has covariates that change with the
chromosome, and it tests one ancestry while adjusting for the others.

The simulated cohort has no relatives, so the example continues without
a transformation (`transform = NULL`). With real data, pass
`transform = C`.

## Step 4. Test each window

`adm_test()` tests all windows of one chromosome. It takes the trait,
the covariates of that chromosome, the local ancestry of the tested
ancestry and that of the other ancestries.

``` r
scan <- do.call(rbind, lapply(seq_len(n_chr), function(j) {
  r <- adm_test(y        = y[keep],
                X        = cov$X[[as.character(j)]],
                L        = LA[[j]][["AFR"]][keep, ],
                L_other  = lapply(LA[[j]][cov$local], function(m) m[keep, ]),
                transform = NULL)                    # with relatives: transform = C
  cbind(chr = j, r)
}))
head(scan, 3)
#>   chr window       beta         se         t  df neglog10p n_other
#> 1   1      1 0.09999521 0.08474404 1.1799675 612 0.6225634       1
#> 2   1      2 0.07996579 0.08274512 0.9664110 612 0.4759672       1
#> 3   1      3 0.03010498 0.08823813 0.3411789 612 0.1348450       1
scan[which.max(scan$neglog10p), ]
#>    chr window      beta         se        t  df neglog10p n_other
#> 68   5      8 0.3300122 0.08765936 3.764711 612     3.738       1
```

Each row gives the estimate `beta` (the difference in the trait per copy
of the tested ancestry, relative to the reference ancestry, between
individuals with the same global ancestry), its standard error, the test
statistic and `neglog10p`. The value is computed on the logarithmic
scale and therefore stays finite for very strong signals. `n_other` is
the number of other ancestries in the model at that window; an ancestry
that does not vary among the included individuals at a window is left
out there.

``` r
plot(scan$neglog10p, pch = 20, col = c("grey35", "grey65")[scan$chr %% 2 + 1],
     xlab = "window (chromosomes 1 to 22)", ylab = expression(-log[10](P)))
```

![](calibrated-adm_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

For many traits, the loop is repeated for each trait. Without relatives,
`y` can be a matrix with one trait per column, and all traits are tested
in one call. With relatives, each trait has its own null model and
therefore its own `transform`.

## Step 5. The genome-wide threshold

Neighboring windows share ancestry, so the tests are correlated and a
Bonferroni correction for the number of windows is too strict. Two
routes are in use.

**STEAM** models the decay of the correlation of local ancestry with
genetic distance and returns the threshold for a family-wise error rate
of 5%. It needs the genetic position of each window and the ancestry
proportions of the included individuals.

``` r
library(STEAM)
# lac: the correlation of local ancestry between pairs of windows, by genetic distance, among the
#      included individuals (see ?get_corr_chr and ?combine_corr_chr of STEAM)
# map: data frame with the chromosome and the genetic position (cM) of each tested window
g_hat <- get_g(lac)                                           # effective number of generations
threshold <- get_thresh_analytic(g = g_hat, map = map, alpha = 0.05, type = "pval")
```

**Permutation** needs no model. The trait is permuted among the included
individuals and the scan repeated. The smallest P value of a permuted
scan behaves as the smallest of `m_eff` independent uniform values,
which gives the effective number of tests.

``` r
set.seed(1)
Yp <- sapply(1:200, function(i) sample(y[keep]))            # 200 permuted traits
pmin_perm <- Reduce(pmax, lapply(seq_len(n_chr), function(j) {
  r <- adm_test(Yp, cov$X[[as.character(j)]], LA[[j]][["AFR"]][keep, ],
                lapply(LA[[j]][cov$local], function(m) m[keep, ]))
  tapply(r$neglog10p, r$trait, max)[as.character(seq_len(ncol(Yp)))] }))
m_eff <- log(2) / median(10^-pmin_perm)
c(windows = nrow(scan), m_eff = round(m_eff), threshold = signif(0.05 / m_eff, 2))
#>   windows     m_eff threshold 
#>  3.30e+02  2.01e+02  2.50e-04
sum(scan$neglog10p > -log10(0.05 / m_eff))                  # windows that pass
#> [1] 1
```

The permuted scans also check the calibration of the test: the median of
the squared test statistics of a permuted trait, divided by 0.455,
should be close to 1.

## Step 6. Is the cohort within the tested range?

The covariate model was tested on simulated traits with one of three
confounders at a strength of 1, 2 or 4 (the standard deviation of the
confounder’s contribution divided by that of the remaining variation).
`adm_confounding()` measures the strength of the same confounders in the
user’s traits. It is meant for a set of traits, such as a proteomics
panel, and reports the largest value.

``` r
# 50 traits: the simulated one and 49 with no relation to ancestry
Y <- cbind(trait1 = y, matrix(rnorm(n * 49), n, dimnames = list(NULL, paste0("trait", 2:50))))
windows <- lapply(LA[c(3, 11, 17)], function(ch) ch$SAS[, c(2, 7, 12)])   # a sample of windows
adm_confounding(cov, Y, local = list(SAS = do.call(cbind, windows)))
#> Strength of ancestry confounding  [AFR, 627 individuals]
#> 
#>   curved effect of global ancestry                           largest 0.101   99th pct 0.097   (50 tests)
#>   shift in individuals with more than 98% of one ancestry    largest 0.089   99th pct 0.088   (50 tests)
#>   local ancestry of SAS at the window                        largest 0.153   99th pct 0.103   (450 tests)
#> 
#>   The model was tested at simulated strengths of 1, 2 and 4. It removed the confounding of
#>   another ancestry's local ancestry at every strength, and reduced the curved effect and the
#>   shift, with no excess of false signals at a strength of 1.
#> 
#>   largest curved effect or shift measured here: 0.101, 9.9 times below the weakest simulated strength
#>   These strengths are upper limits: a trait can follow these variables for other reasons.
```

The model removes the confounding by the local ancestry of another
ancestry at every strength tested. It reduces the curved effect of
global ancestry and the shift in individuals of almost one ancestry,
without removing them, and at a strength of 1 it gave no more false
signals than with no confounder. The last lines of the output therefore
compare the largest curved effect or shift of the cohort with 1. The
strengths are upper limits, because a trait can follow global ancestry
for reasons that are not confounding; here `trait1` does so by
construction.

## Why not a simpler model

`adm_covariates()` can build each of the nested models, so that their
effect can be seen in the user’s own data. Model 1 holds only a linear
term in global ancestry. Model 6 adds global ancestry computed from the
whole genome to the recommended model.

``` r
at_signal <- function(model) {
  cv <- adm_covariates(g, focal = "AFR", reference = "EUR", base = data.frame(age = age, sex = sex),
                       pcs = pcs, cut = thr, model = model, chromosomes = 5)
  other <- if (length(cv$local)) lapply(LA[[5]][cv$local], function(m) m[keep, 8, drop = FALSE])
  adm_test(y[keep], cv$X[[1]], LA[[5]][["AFR"]][keep, 8, drop = FALSE], other)$neglog10p
}
round(c(model1 = at_signal(1), model5 = at_signal(5), model6 = at_signal(6)), 2)
#> model1 model5 model6 
#>   4.17   3.74   0.95
```

Model 6 is offered for this comparison only. Its extra term contains the
chromosome under test.

## The complete scan in one place

``` r
g    <- adm_loco(q_chr)                                         # global ancestry, with and without each chromosome
thr  <- adm_threshold(g$q[, "AFR"], curve = "AFR")              # 1. whom to include
cov  <- adm_covariates(g, focal = "AFR", reference = "EUR",     # 2. what to adjust for
                       base = covariates, pcs = pcs, cut = thr)
keep <- cov$include

for (trait in traits) {
  nm <- fitNullModel(..., covars = names(Z), cov.mat = K)       # 3. relatedness (GENESIS)
  for (j in 1:22)
    adm_test(y[keep], cov$X[[as.character(j)]],                 # 4. test each window
             L = LA[[j]][["AFR"]][keep, ],
             L_other = lapply(LA[[j]][cov$local], function(m) m[keep, ]),
             transform = nm$cholSigmaInv)
}
# 5. genome-wide threshold: STEAM or permutation
adm_confounding(cov, Y)                                         # 6. range of confounding
```
