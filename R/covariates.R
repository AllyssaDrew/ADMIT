# GRCh38 autosome lengths in base pairs, the default weights of adm_loco().
.chr_len <- c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973, 145138636,
              138394717, 133797422, 135086622, 133275309, 114364328, 107043718, 101991189, 90338345,
              83257441, 80373285, 58617616, 64444167, 46709983, 50818468)

#' Global ancestry with and without each chromosome
#'
#' An admixture-mapping scan adjusts for global ancestry. Global ancestry computed from the whole
#' genome contains the chromosome under test, so adjusting for it removes part of the signal being
#' tested. This function returns, next to the whole-genome shares, the shares computed without each
#' chromosome in turn; [adm_covariates()] uses the second set.
#'
#' @param q_chr A list with one element per chromosome. Each element is a matrix of ancestry shares
#'   on that chromosome, one row per individual and one named column per ancestry. The per-chromosome
#'   `.Q` files of RFMix have this layout. Rows must be in the same order in every element.
#' @param weights One positive number per chromosome: its weight in the genome-wide average, for
#'   example its length. Default: the GRCh38 lengths of chromosomes 1-22, used when `q_chr` has 22
#'   elements.
#' @return An object of class `admit_loco`: `q`, the whole-genome shares, and `loco`, a list with the
#'   shares computed without each chromosome.
#' @examples
#' set.seed(1)
#' q <- runif(50, 0, .5)
#' q_chr <- lapply(1:22, function(j) { a <- pmin(pmax(q + rnorm(50, 0, .03), 0), 1)
#'   cbind(AFR = a, EUR = 1 - a) })
#' g <- adm_loco(q_chr)
#' range(g$q[, "AFR"] - g$loco[[1]][, "AFR"])
#' @export
adm_loco <- function(q_chr, weights = NULL) {
  if (!is.list(q_chr) || length(q_chr) < 2L) stop("`q_chr` must be a list with one matrix per chromosome")
  q_chr <- lapply(q_chr, as.matrix)
  d <- vapply(q_chr, nrow, 0L); cn <- colnames(q_chr[[1]])
  if (length(unique(d)) != 1L) stop("every element of `q_chr` must have the same number of rows")
  if (is.null(cn)) stop("the columns of `q_chr` must be named by ancestry")
  if (!all(vapply(q_chr, function(m) identical(colnames(m), cn), NA)))
    stop("every element of `q_chr` must have the same ancestry columns in the same order")
  if (is.null(weights)) {
    if (length(q_chr) != 22L) stop("give `weights` (one per chromosome) unless `q_chr` has 22 elements")
    weights <- .chr_len
  }
  if (length(weights) != length(q_chr) || any(!is.finite(weights)) || any(weights <= 0))
    stop("`weights` must be one positive number per chromosome")
  if (anyNA(unlist(q_chr, use.names = FALSE))) stop("`q_chr` contains missing values")
  tot <- Reduce(`+`, Map(function(m, w) m * w, q_chr, weights)); W <- sum(weights)
  loco <- Map(function(m, w) (tot - m * w) / (W - w), q_chr, weights)
  names(loco) <- if (is.null(names(q_chr))) as.character(seq_along(q_chr)) else names(q_chr)
  structure(list(q = tot / W, loco = loco, weights = weights), class = "admit_loco")
}

# Principal components made orthogonal to the other covariates: residuals of the components on `X`,
# ordered by standard deviation, then the first `m` orthonormal directions.
.rpc <- function(pcs, X, m) {
  R <- qr.resid(qr(X), pcs)
  R <- R[, order(-apply(R, 2, stats::sd)), drop = FALSE]
  q <- qr(R); Q <- qr.Q(q)[, seq_len(min(m, q$rank)), drop = FALSE]
  colnames(Q) <- paste0("rPC", seq_len(ncol(Q))); Q
}

.base_matrix <- function(base, n) {
  if (is.null(base)) return(matrix(1, n, 1, dimnames = list(NULL, "(Intercept)")))
  if (is.matrix(base)) {
    if (nrow(base) != n) stop("`base` must have one row per individual")
    if (is.null(colnames(base))) colnames(base) <- paste0("base", seq_len(ncol(base)))
    has1 <- any(apply(base, 2, function(v) all(v == v[1])))
    return(if (has1) base else cbind(`(Intercept)` = 1, base))
  }
  base <- as.data.frame(base)
  if (nrow(base) != n) stop("`base` must have one row per individual")
  if (anyNA(base)) stop("`base` contains missing values; remove or impute them first")
  stats::model.matrix(~ ., base)
}

#' Covariates of a calibrated admixture-mapping scan
#'
#' Builds the covariates of the scan for each tested chromosome. The model has five nested levels,
#' each of which closes one route to a false signal:
#' \enumerate{
#'   \item the user's covariates, principal components and a linear term in the global share of the
#'         tested ancestry;
#'   \item the square and the cube of that share;
#'   \item an indicator, for each ancestry, of the individuals whose largest global share is that
#'         ancestry and exceeds `pure`;
#'   \item the global shares of the other ancestries (all but the reference);
#'   \item the local ancestry of those other ancestries at the tested window.
#' }
#' Every global share is computed without the chromosome under test, and the principal components
#' are made orthogonal to the other covariates before they enter. Level 5 is the recommended model.
#' Its matrix equals that of level 4: the local ancestry of the other ancestries changes from window
#' to window and is supplied at the time of testing (see `local` in the value and [adm_test()]).
#' Level 6 adds a cubic in the whole-genome share of the tested ancestry. It is offered for
#' comparison only: that term contains the chromosome under test and removes real signals.
#'
#' @param q An `admit_loco` object from [adm_loco()], or a matrix of whole-genome ancestry shares
#'   (one row per individual, one named column per ancestry) together with `q_loco`.
#' @param q_loco When `q` is a matrix: a list with one matrix per chromosome, the shares computed
#'   without that chromosome.
#' @param focal The tested ancestry (a column name).
#' @param reference The ancestry that receives no term of its own. Default: the ancestry other than
#'   `focal` with the largest mean share among the included individuals.
#' @param base The user's own covariates (for example age, sex and batch): a data frame, expanded with
#'   `model.matrix()`, or a numeric matrix. An intercept is added if absent.
#' @param pcs Matrix of principal components, or `NULL` for none.
#' @param n_pcs Number of orthogonalised components kept.
#' @param include Logical or integer vector selecting the individuals of the scan. Alternatively
#'   give `cut`.
#' @param cut An inclusion threshold, or an `admit_threshold` object from [adm_threshold()] (its
#'   detection optimum is used): individuals are included when their whole-genome share of `focal`
#'   lies between `cut` and `1 - cut`.
#' @param model Level of the model, 1 to 6.
#' @param pure Threshold of the indicators of level 3.
#' @param chromosomes Chromosomes for which a matrix is built; default all.
#' @return An object of class `admit_covariates` with
#'   \item{X}{a list with one covariate matrix per chromosome, rows in the order of `include`;}
#'   \item{X_null}{covariates for a null model fitted once per trait (for example by GENESIS): the
#'     user's covariates, the first `n_pcs` components and the whole-genome share of `focal`;}
#'   \item{local}{the ancestries whose local ancestry must be added at each tested window (empty
#'     below level 5);}
#'   \item{include}{the indices of the included individuals;}
#'   \item{rank}{the rank of each matrix.}
#' @seealso [adm_test()], [adm_confounding()]
#' @examples
#' set.seed(1); n <- 400
#' qa <- c(runif(300, .02, .9), runif(100, 0, .01)); qs <- runif(n, 0, .05) * (1 - qa)
#' q_chr <- lapply(1:22, function(j) { a <- pmin(pmax(qa + rnorm(n, 0, .03), 0), 1)
#'   s <- pmin(qs, 1 - a); cbind(AFR = a, SAS = s, EUR = 1 - a - s) })
#' g <- adm_loco(q_chr)
#' cv <- adm_covariates(g, focal = "AFR", base = data.frame(age = rnorm(n, 50, 8)),
#'                      pcs = matrix(rnorm(n * 5), n), cut = 0.005)
#' cv
#' @export
adm_covariates <- function(q, q_loco = NULL, focal, reference = NULL, base = NULL, pcs = NULL,
                           n_pcs = 5, include = NULL, cut = NULL, model = 5, pure = 0.98,
                           chromosomes = NULL) {
  if (inherits(q, "admit_loco")) { q_loco <- q$loco; q <- q$q }
  q <- as.matrix(q); n <- nrow(q); anc <- colnames(q)
  if (is.null(anc)) stop("the columns of `q` must be named by ancestry")
  if (is.null(q_loco)) stop("give an `admit_loco` object, or `q` together with `q_loco`")
  if (!focal %in% anc) stop("`focal` is not a column of `q`")
  if (length(model) != 1L || !model %in% 1:6) stop("`model` must be one of 1 to 6")
  q_loco <- lapply(q_loco, as.matrix)
  if (is.null(names(q_loco))) names(q_loco) <- as.character(seq_along(q_loco))
  for (m in q_loco) if (nrow(m) != n || !identical(colnames(m), anc))
    stop("every element of `q_loco` must match `q` in rows and ancestry columns")
  B <- .base_matrix(base, n)
  if (!is.null(pcs)) { pcs <- as.matrix(pcs); if (nrow(pcs) != n) stop("`pcs` must have one row per individual") }

  if (!is.null(cut)) {
    if (!is.null(include)) stop("give `include` or `cut`, not both")
    if (inherits(cut, "admit_threshold")) cut <- cut$detection$cut
    include <- q[, focal] > cut & q[, focal] < 1 - cut
  }
  idx <- if (is.null(include)) seq_len(n) else if (is.logical(include)) which(include) else as.integer(include)
  ok <- stats::complete.cases(q[idx, , drop = FALSE]) & (if (is.null(pcs)) TRUE else stats::complete.cases(pcs[idx, , drop = FALSE]))
  if (!all(ok)) { warning(sum(!ok), " included individuals dropped for missing ancestry or principal components", call. = FALSE)
    idx <- idx[ok] }
  if (length(idx) < 30L) stop("fewer than 30 individuals included")

  if (is.null(reference)) {
    cand <- setdiff(anc, focal)
    reference <- cand[which.max(colMeans(q[idx, cand, drop = FALSE]))]
  }
  if (!reference %in% anc || reference == focal) stop("`reference` must be an ancestry other than `focal`")
  others <- setdiff(anc, c(focal, reference))

  # indicators of individuals who are almost entirely of one ancestry, built on whole-genome shares
  # and kept only where some included individual qualifies
  qi <- q[idx, , drop = FALSE]
  mx <- do.call(pmax, as.data.frame(qi)); am <- anc[max.col(qi, ties.method = "first")]
  IND <- vapply(anc, function(a) as.numeric(mx > pure & am == a), numeric(length(idx)))
  IND <- IND[, apply(IND, 2, stats::sd) > 0, drop = FALSE]
  if (ncol(IND)) colnames(IND) <- paste0("pure_", colnames(IND))

  chr <- if (is.null(chromosomes)) names(q_loco) else as.character(chromosomes)
  if (!all(chr %in% names(q_loco))) stop("`chromosomes` not found in `q_loco`")
  Bi <- B[idx, , drop = FALSE]
  X <- lapply(chr, function(j) {
    L <- q_loco[[j]][idx, , drop = FALSE]; qf <- L[, focal]
    core <- if (model == 1L) cbind(Bi, matrix(qf, ncol = 1, dimnames = list(NULL, paste0("q_", focal)))) else {
      pol <- stats::poly(qf, 3); colnames(pol) <- paste0("q_", focal, "_", 1:3); cbind(Bi, pol) }
    if (model >= 3L && ncol(IND)) core <- cbind(core, IND)
    if (model >= 4L && length(others)) {
      QN <- L[, others, drop = FALSE]; colnames(QN) <- paste0("q_", others); core <- cbind(core, QN) }
    if (model == 6L) { pg <- stats::poly(qi[, focal], 3); colnames(pg) <- paste0("qgenome_", focal, "_", 1:3)
      core <- cbind(core, pg) }
    if (!is.null(pcs)) core <- cbind(core, .rpc(pcs[idx, , drop = FALSE], core, n_pcs))
    core
  })
  names(X) <- chr
  Xn <- Bi
  if (!is.null(pcs)) { p <- pcs[idx, seq_len(min(n_pcs, ncol(pcs))), drop = FALSE]
    colnames(p) <- paste0("PC", seq_len(ncol(p))); Xn <- cbind(Xn, p) }
  Xn <- cbind(Xn, matrix(qi[, focal], ncol = 1, dimnames = list(NULL, paste0("q_", focal))))
  structure(list(
    X = X, X_null = Xn, local = if (model >= 5L) others else character(0),
    include = idx, focal = focal, reference = reference, others = others, model = model, pure = pure,
    n = length(idx), n_total = n, rank = vapply(X, function(m) qr(m)$rank, 0L),
    indicators = sub("^pure_", "", colnames(IND)), n_pure = if (ncol(IND)) colSums(IND) else numeric(0),
    inputs = list(base = Bi, pcs = if (is.null(pcs)) NULL else pcs[idx, seq_len(min(n_pcs, ncol(pcs))), drop = FALSE],
                  q = qi)
  ), class = "admit_covariates")
}

#' @export
print.admit_covariates <- function(x, ...) {
  lv <- c("linear global share of the tested ancestry", "its square and cube",
          "indicators of individuals of almost one ancestry", "global shares of the other ancestries",
          "local ancestry of the other ancestries at the tested window",
          "cubic in the WHOLE-GENOME share of the tested ancestry")
  cat(sprintf("Covariates of an admixture-mapping scan  [model %d]\n\n", x$model))
  cat(sprintf("  tested ancestry      %s   (reference: %s)\n", x$focal, x$reference))
  cat(sprintf("  individuals          %s of %s\n", format(x$n, big.mark = ","), format(x$n_total, big.mark = ",")))
  cat(sprintf("  chromosomes          %d matrices, %d columns each (rank %s)\n", length(x$X), ncol(x$X[[1]]),
              paste(unique(range(x$rank)), collapse = "-")))
  cat("  global ancestry      computed without the chromosome under test\n")
  cat("\n  terms beyond the user's covariates and principal components\n")
  for (i in seq_len(x$model)) cat(sprintf("    %d  %s\n", i, lv[i]))
  if (x$model >= 3L) {
    if (length(x$indicators)) cat(sprintf("\n  indicators (share > %.2f): %s\n", x$pure,
        paste(sprintf("%s (%s)", x$indicators, format(x$n_pure, big.mark = ",")), collapse = ", ")))
    else cat(sprintf("\n  no included individual exceeds %.2f of one ancestry: no indicator\n", x$pure))
  }
  if (length(x$local)) cat(sprintf("\n  add at every window  local ancestry of %s  (see adm_test())\n",
                                   paste(x$local, collapse = ", ")))
  if (x$model == 6L) cat("\n  Model 6 contains the chromosome under test and removes real signals. Use it for comparison only.\n")
  invisible(x)
}
