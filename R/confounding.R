#' Strength of ancestry confounding in a cohort
#'
#' The covariate model of [adm_covariates()] was tested on simulated traits with no effect of local
#' ancestry and one of three confounders added at a strength of 1, 2 or 4, where the strength is the
#' standard deviation of the confounder's contribution divided by that of the remaining variation.
#' This function measures the strength of the same three confounders in the user's own traits, so
#' that it can be compared with the simulated range.
#'
#' For each trait, the squared correlation `r2` between the trait and the confounder is computed
#' after both have been regressed on the covariates that the confounder was built to escape, and
#' converted to a strength `sqrt(r2 / (1 - r2))`. The confounders are
#' \describe{
#'   \item{curved}{the square of the global share of the tested ancestry, given the user's
#'     covariates, the principal components and the share itself;}
#'   \item{shift}{an indicator of the individuals with more than `pure` of one ancestry, given the
#'     same covariates and a cubic in the share;}
#'   \item{other}{the local ancestry of another ancestry at a window, given the covariates of
#'     `curved`. Computed only when `local` is supplied.}
#' }
#' The values are upper limits on confounding: a trait can be associated with these variables for
#' reasons other than confounding. Ordinary least squares is used and relatedness is ignored, which
#' affects the precision of a strength and not its expectation. For `shift` and `other`, missing
#' trait values are set to the mean of the trait.
#'
#' @param cov An `admit_covariates` object from [adm_covariates()].
#' @param y Matrix of traits, one column per trait, with one row per individual of the cohort or one
#'   row per included individual. A vector is taken as one trait.
#' @param local Optional named list, one element per other ancestry: a matrix of its local ancestry
#'   dosage at a sample of windows (rows as in `y`, one column per window). A few hundred windows
#'   drawn at random are enough.
#' @param min_group The shift is computed only if at least this many included individuals fall on
#'   each side of the indicator.
#' @return An object of class `admit_confounding`: `summary`, one row per confounder with the largest
#'   and the 99th-percentile strength; `by_trait`, the strength of `curved` and `shift` for each
#'   trait; and `margin`, the weakest simulated strength (1) divided by the largest strength measured
#'   for `curved` and `shift`, the two confounders that the model reduces without removing.
#' @seealso [adm_covariates()]
#' @examples
#' set.seed(1); n <- 400
#' qa <- c(runif(300, .02, .9), runif(100, 0, .01))
#' q_chr <- lapply(1:22, function(j) { a <- pmin(pmax(qa + rnorm(n, 0, .03), 0), 1)
#'   cbind(AFR = a, EUR = 1 - a) })
#' cv <- adm_covariates(adm_loco(q_chr), focal = "AFR", pcs = matrix(rnorm(n * 5), n))
#' adm_confounding(cv, matrix(rnorm(n * 30), n))
#' @export
adm_confounding <- function(cov, y, local = NULL, min_group = 20) {
  if (!inherits(cov, "admit_covariates")) stop("`cov` must come from adm_covariates()")
  sub <- function(M) { M <- as.matrix(M)
    if (nrow(M) == cov$n_total) M[cov$include, , drop = FALSE] else if (nrow(M) == cov$n) M else
      stop("rows must match the cohort (", cov$n_total, ") or the included individuals (", cov$n, ")") }
  P <- sub(y); storage.mode(P) <- "double"
  if (is.null(colnames(P))) colnames(P) <- paste0("trait", seq_len(ncol(P)))
  n <- cov$n; q <- cov$inputs$q[, cov$focal]
  X0 <- cbind(cov$inputs$base, cov$inputs$pcs)
  dl <- function(r2) sqrt(r2 / (1 - r2))
  row <- function(lab, r2, top = NA_character_) data.frame(confounder = lab, n_tests = length(r2),
    r2_max = max(r2), strength_p99 = dl(stats::quantile(r2, .99, names = FALSE)), strength_max = dl(max(r2)),
    r2_max_by_chance = stats::qchisq(1 - 1 / length(r2), 1) / n, trait_at_max = top, stringsAsFactors = FALSE)
  out <- list(); bt <- data.frame(trait = colnames(P), curved = NA_real_, shift = NA_real_, stringsAsFactors = FALSE)

  # curved: complete cases of each trait
  X1 <- cbind(X0, q)
  r2 <- vapply(seq_len(ncol(P)), function(j) { v <- P[, j]; ok <- !is.na(v)
    if (sum(ok) < ncol(X1) + 10L) return(NA_real_)
    qq <- qr(X1[ok, , drop = FALSE]); f <- qr.resid(qq, q[ok]^2); r <- qr.resid(qq, v[ok])
    if (stats::sd(f) == 0 || stats::sd(r) == 0) return(NA_real_); stats::cor(r, f)^2 }, 0)
  bt$curved <- dl(r2); g <- is.finite(r2)
  if (any(g)) out$curved <- row("curved effect of global ancestry", r2[g], bt$trait[g][which.max(r2[g])])

  Pm <- apply(P, 2, function(v) { v[is.na(v)] <- mean(v, na.rm = TRUE); v })
  keep <- apply(Pm, 2, function(v) all(is.finite(v)) && stats::sd(v) > 0)
  dom <- as.numeric(do.call(pmax, as.data.frame(cov$inputs$q)) > cov$pure)
  if (sum(dom) >= min_group && n - sum(dom) >= min_group) {
    q1 <- qr(cbind(X0, stats::poly(q, 3))); f <- qr.resid(q1, dom)
    r2 <- rep(NA_real_, ncol(P)); r2[keep] <- as.numeric(stats::cor(qr.resid(q1, Pm[, keep, drop = FALSE]), f)^2)
    bt$shift <- dl(r2); g <- is.finite(r2)
    if (any(g)) out$shift <- row(sprintf("shift in individuals with more than %g%% of one ancestry", 100 * cov$pure),
                                 r2[g], bt$trait[g][which.max(r2[g])])
  }
  if (!is.null(local)) {
    if (!is.list(local) || is.null(names(local))) stop("`local` must be a list named by ancestry")
    q2 <- qr(X1); RP <- qr.resid(q2, Pm[, keep, drop = FALSE])
    for (a in names(local)) { S <- sub(local[[a]]); storage.mode(S) <- "double"
      S <- S[, apply(S, 2, stats::sd) > 0, drop = FALSE]; if (!ncol(S)) next
      r2 <- as.numeric(stats::cor(RP, qr.resid(q2, S))^2); r2 <- r2[is.finite(r2)]
      if (length(r2)) out[[paste0("other_", a)]] <- row(sprintf("local ancestry of %s at the window", a), r2) }
  }
  s <- do.call(rbind, out); rownames(s) <- NULL
  gl <- s$strength_max[names(out) %in% c("curved", "shift")]
  structure(list(summary = s, by_trait = bt, margin = if (length(gl)) 1 / max(gl) else NA_real_,
                 n = n, focal = cov$focal, simulated = c(1, 2, 4)), class = "admit_confounding")
}

#' @export
print.admit_confounding <- function(x, ...) {
  cat(sprintf("Strength of ancestry confounding  [%s, %s individuals]\n\n", x$focal, format(x$n, big.mark = ",")))
  s <- x$summary
  for (i in seq_len(nrow(s)))
    cat(sprintf("  %-58s largest %.3f   99th pct %.3f   (%s tests)\n", s$confounder[i], s$strength_max[i],
                s$strength_p99[i], format(s$n_tests[i], big.mark = ",")))
  cat("\n  The model was tested at simulated strengths of 1, 2 and 4. It removed the confounding of\n")
  cat("  another ancestry's local ancestry at every strength, and reduced the curved effect and the\n")
  cat("  shift, with no excess of false signals at a strength of 1.\n")
  if (is.finite(x$margin)) {
    cat(sprintf("\n  largest curved effect or shift measured here: %.3f, %s the weakest simulated strength\n",
                1 / x$margin, if (x$margin >= 1) sprintf("%.1f times below", x$margin) else "ABOVE"))
    if (x$margin < 1) cat("  The cohort lies outside the range in which the model was tested.\n")
  }
  cat("  These strengths are upper limits: a trait can follow these variables for other reasons.\n")
  invisible(x)
}
