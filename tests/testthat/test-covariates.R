sim_q <- function(n = 400, seed = 1) {
  set.seed(seed)
  qa <- c(runif(n * 3 / 4, .02, .9), runif(n / 4, 0, .01)); qs <- runif(n, 0, .05) * (1 - qa)
  lapply(1:22, function(j) { a <- pmin(pmax(qa + rnorm(n, 0, .03), 0), 1); s <- pmin(qs, 1 - a)
    cbind(AFR = a, SAS = s, EUR = 1 - a - s) })
}

test_that("adm_loco leaves the chromosome out and weights the others", {
  q_chr <- sim_q(); w <- seq(2, 1, length.out = 22)
  g <- adm_loco(q_chr, weights = w)
  whole <- Reduce(`+`, Map(`*`, q_chr, w)) / sum(w)
  expect_equal(g$q, whole)
  without5 <- Reduce(`+`, Map(`*`, q_chr[-5], w[-5])) / sum(w[-5])
  expect_equal(g$loco[[5]], without5)
  expect_error(adm_loco(q_chr[1:5]), "weights")
  expect_s3_class(adm_loco(q_chr), "admit_loco")
})

test_that("the covariates of a chromosome do not depend on that chromosome, except in model 6", {
  q_chr <- sim_q(); n <- nrow(q_chr[[1]]); set.seed(2); pcs <- matrix(rnorm(n * 6), n)
  inc <- adm_loco(q_chr)$q[, "AFR"] > .005
  alt <- q_chr; alt[[7]][, "AFR"] <- rev(alt[[7]][, "AFR"]); alt[[7]][, "EUR"] <- 1 - alt[[7]][, "AFR"] - alt[[7]][, "SAS"]
  f <- function(qc, m) adm_covariates(adm_loco(qc), focal = "AFR", reference = "EUR", pcs = pcs, include = inc, model = m)
  expect_equal(f(q_chr, 5)$X[["7"]][, 1:4], f(alt, 5)$X[["7"]][, 1:4])
  expect_false(isTRUE(all.equal(f(q_chr, 5)$X[["8"]][, 2:4], f(alt, 5)$X[["8"]][, 2:4])))
  expect_false(isTRUE(all.equal(f(q_chr, 6)$X[["7"]], f(alt, 6)$X[["7"]])))
})

test_that("the six models are nested and the principal components are orthogonal to the rest", {
  q_chr <- sim_q(); n <- nrow(q_chr[[1]]); set.seed(3); pcs <- matrix(rnorm(n * 6), n)
  g <- adm_loco(q_chr)
  nc <- vapply(1:6, function(m) ncol(adm_covariates(g, focal = "AFR", pcs = pcs, cut = .005, model = m)$X[[1]]), 0L)
  expect_true(all(diff(nc) >= 0)); expect_equal(nc[4], nc[5]); expect_equal(nc[6] - nc[5], 3L)
  cv <- adm_covariates(g, focal = "AFR", pcs = pcs, cut = .005)
  expect_s3_class(cv, "admit_covariates")
  expect_equal(cv$reference, "EUR"); expect_equal(cv$local, "SAS")
  X <- cv$X[[3]]; r <- grep("^rPC", colnames(X))
  expect_length(r, 5)
  expect_lt(max(abs(crossprod(X[, -r], X[, r]))), 1e-8)
  expect_equal(adm_covariates(g, focal = "AFR", cut = .005, model = 3)$local, character(0))
  expect_equal(nrow(cv$X_null), cv$n)
  # an indicator exists only where some included individual qualifies
  expect_true(all(cv$n_pure > 0))
  expect_error(adm_covariates(g, focal = "AFR", cut = .005, include = 1:10), "not both")
  expect_output(print(cv), "without the chromosome under test")
})

test_that("adm_test agrees with lm, with generalised least squares, and drops a constant ancestry", {
  set.seed(4); n <- 300
  X <- cbind(1, rnorm(n), rbinom(n, 1, .4)); L <- matrix(rbinom(n * 6, 2, .3), n)
  O <- matrix(rbinom(n * 6, 2, .1), n); O[, 2] <- 0
  y <- .4 * L[, 3] + rnorm(n)
  r <- adm_test(y, X, L, list(SAS = O))
  co <- summary(lm(y ~ 0 + X + L[, 3] + O[, 3]))
  expect_equal(r$beta[3], co$coefficients[4, 1]); expect_equal(r$se[3], co$coefficients[4, 2])
  expect_equal(r$df[3], co$df[2]); expect_equal(r$neglog10p[3], -log10(co$coefficients[4, 4]))
  expect_equal(r$n_other, c(1, 0, 1, 1, 1, 1))
  co2 <- summary(lm(y ~ 0 + X + L[, 2]))
  expect_equal(r$beta[2], co2$coefficients[4, 1]); expect_equal(r$df[2], co2$df[2])
  # a transformation C with C C' = Sigma^-1 gives generalised least squares
  S <- diag(runif(n, .5, 2)); C <- solve(chol(S))
  rt <- adm_test(y, X, L[, 3], transform = C)
  Z <- cbind(X, L[, 3]); Si <- solve(S); b <- solve(t(Z) %*% Si %*% Z, t(Z) %*% Si %*% y)
  expect_equal(rt$beta, b[4])
  # several traits at once
  Y <- cbind(a = y, b = rnorm(n)); rr <- adm_test(Y, X, L)
  expect_equal(nrow(rr), 12L); expect_equal(rr$beta[rr$trait == "a"], adm_test(y, X, L)$beta)
  # very strong signals keep a finite value
  expect_true(is.finite(adm_test(50 * L[, 1] + rnorm(n, 0, .01), X, L[, 1])$neglog10p))
  expect_error(adm_test(c(NA, y[-1]), X, L), "missing")
})

test_that("adm_confounding recovers a planted curved effect and reports the margin", {
  q_chr <- sim_q(n = 2000, seed = 5); n <- 2000; set.seed(6); pcs <- matrix(rnorm(n * 5), n)
  cv <- adm_covariates(adm_loco(q_chr), focal = "AFR", pcs = pcs)
  q <- cv$inputs$q[, "AFR"]; f <- qr.resid(qr(cbind(1, pcs, q)), q^2); f <- f / sd(f)
  Y <- cbind(planted = 0.5 * f + rnorm(n), matrix(rnorm(n * 20), n))
  cf <- adm_confounding(cv, Y)
  expect_s3_class(cf, "admit_confounding")
  expect_equal(cf$by_trait$curved[1], 0.5, tolerance = 0.15)
  expect_equal(cf$summary$trait_at_max[1], "planted")
  expect_equal(cf$margin, 1 / max(cf$summary$strength_max[1:2]))
  L <- matrix(rbinom(n * 10, 2, .05), n)
  expect_true(any(grepl("SAS", adm_confounding(cv, Y, local = list(SAS = L))$summary$confounder)))
  expect_output(print(cf), "weakest simulated strength")
  expect_error(adm_confounding(cv, Y[1:10, ]), "rows must match")
})
