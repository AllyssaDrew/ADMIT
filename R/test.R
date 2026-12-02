#' Test local ancestry at a set of windows
#'
#' Regresses a trait on the local ancestry dosage of the tested ancestry at each window, given the
#' covariates and, at the same window, the local ancestry of the other ancestries. Only the
#' coefficient of the tested ancestry is tested. The function performs the regression and nothing
#' else: it does not fit a mixed model. For a cohort with relatives, fit a null model first (for
#' example with GENESIS) and pass the resulting transformation as `transform`; all variables are
#' then transformed before the regression (see the vignette on a calibrated scan).
#'
#' @param y Trait: a numeric vector, or a matrix with one column per trait. No missing values.
#' @param X Covariate matrix for the chromosome of these windows, for example one element of `X`
#'   from [adm_covariates()].
#' @param L Local ancestry dosage of the tested ancestry: a matrix with one row per individual and
#'   one column per window (or a vector for one window).
#' @param L_other Named list of matrices shaped like `L`, one per other ancestry, or `NULL`. At a
#'   window where one of them does not vary among the individuals, it is left out.
#' @param transform Optional matrix `C` such that `crossprod(C, v)` is the transformed variable, for
#'   example `cholSigmaInv` of a GENESIS null model. `NULL` leaves the variables unchanged.
#' @return A data frame with one row per window (and per trait): the estimate `beta`, its standard
#'   error `se`, the statistic `t`, its degrees of freedom `df`, `neglog10p` (computed on the
#'   logarithmic scale, so that it stays finite for very strong signals) and `n_other`, the number of
#'   other ancestries in the model at that window.
#' @examples
#' set.seed(1); n <- 500
#' X <- cbind(1, rnorm(n)); L <- matrix(rbinom(n * 20, 2, .3), n)
#' y <- 0.3 * L[, 7] + rnorm(n)
#' r <- adm_test(y, X, L)
#' r[which.max(r$neglog10p), ]
#' @export
adm_test <- function(y, X, L, L_other = NULL, transform = NULL) {
  X <- as.matrix(X); n <- nrow(X)
  Y <- as.matrix(y); L <- as.matrix(L)
  if (nrow(Y) != n || nrow(L) != n) stop("`y`, `X` and `L` must have one row per individual")
  if (anyNA(Y) || anyNA(X) || anyNA(L)) stop("missing values are not allowed; subset the individuals first")
  if (!is.null(L_other)) {
    if (!is.list(L_other)) L_other <- list(L_other)
    L_other <- lapply(L_other, as.matrix)
    for (m in L_other) if (!identical(dim(m), dim(L))) stop("every element of `L_other` must have the dimensions of `L`")
    if (is.null(names(L_other))) names(L_other) <- paste0("other", seq_along(L_other))
  }
  wh <- if (is.null(transform)) function(M) M else {
    if (!identical(dim(transform), c(n, n))) stop("`transform` must be an n x n matrix")
    function(M) as.matrix(crossprod(transform, M)) }
  storage.mode(L) <- "double"
  qq <- qr(wh(X)); df0 <- n - qq$rank - 1L
  RY <- qr.resid(qq, wh(Y)); yy <- colSums(RY^2)
  A <- qr.resid(qq, wh(L)); nw <- ncol(A); nt <- ncol(RY); k <- length(L_other)
  N <- lapply(L_other, function(m) { storage.mode(m) <- "double"; qr.resid(qq, wh(m)) })
  beta <- se <- matrix(NA_real_, nw, nt); dfv <- rep(NA_integer_, nw); kv <- integer(nw)
  for (w in seq_len(nw)) {
    a <- A[, w]; den <- sum(a^2); num <- as.numeric(crossprod(RY, a)); ryy <- yy; kk <- 0L
    if (k) {
      Nw <- do.call(cbind, lapply(N, function(m) m[, w]))
      ok <- colSums(Nw^2) > 1e-8
      if (any(ok)) {
        Nw <- Nw[, ok, drop = FALSE]
        iv <- tryCatch(solve(crossprod(Nw)), error = function(e) NULL)
        if (!is.null(iv)) {
          ga <- as.numeric(crossprod(Nw, a)); gy <- crossprod(Nw, RY)
          den <- den - sum(ga * (iv %*% ga)); num <- num - as.numeric(crossprod(gy, iv %*% ga))
          ryy <- ryy - colSums(gy * (iv %*% gy)); kk <- sum(ok)
        }
      }
    }
    if (!is.finite(den) || den <= 1e-9) next
    b <- num / den; df <- df0 - kk
    beta[w, ] <- b; se[w, ] <- sqrt((ryy - b^2 * den) / df / den); dfv[w] <- df; kv[w] <- kk
  }
  t <- beta / se
  lp <- -(log(2) + stats::pt(-abs(t), rep(dfv, nt), log.p = TRUE)) / log(10)
  out <- data.frame(window = rep(if (is.null(colnames(L))) seq_len(nw) else colnames(L), nt),
                    beta = as.numeric(beta), se = as.numeric(se), t = as.numeric(t), df = rep(dfv, nt),
                    neglog10p = as.numeric(lp), n_other = rep(kv, nt), stringsAsFactors = FALSE)
  if (nt > 1L) out <- cbind(trait = rep(if (is.null(colnames(Y))) seq_len(nt) else colnames(Y), each = nw), out,
                            stringsAsFactors = FALSE)
  out
}
