# Two-parameter logistic model estimated by marginal maximum likelihood
# P(x_ij = 1 | theta) = plogis(a_j * theta + d_j), with b_j = -d_j / a_j.

.quad <- function(nq = 61, lim = 6) {
  q <- seq(-lim, lim, length.out = nq)
  w <- dnorm(q)
  list(q = q, w = w / sum(w))
}

# log-likelihood pieces for one group whose ability is N(mu, s^2)
.group_ll <- function(X, a, d, mu, s, Q) {
  th <- mu + s * Q$q
  P <- plogis(outer(th, a) + matrix(d, length(th), length(a), byrow = TRUE))
  P <- pmin(pmax(P, 1e-12), 1 - 1e-12)
  LP <- X %*% t(log(P)) + (1 - X) %*% t(log(1 - P))      # N x K
  LP <- LP + rep(log(Q$w), each = nrow(LP))
  m <- LP[cbind(seq_len(nrow(LP)), max.col(LP, ties.method = "first"))]
  E <- exp(LP - m)
  Li <- rowSums(E)
  post <- E / Li
  R <- crossprod(post, X)                                   # K x J expected correct
  nk <- colSums(post)
  resid <- R - nk * P                                       # K x J
  list(ll = sum(m + log(Li)), th = th, resid = resid, post = post)
}

#' Fit a single-group 2PL model, ability fixed to N(0, 1)
#'
#' @param X 0/1 response matrix (persons x items), no missing values.
#' @param nq number of quadrature points.
#' @return list with a, b, d, vcov of (a, d), and per-item (a, b) covariances.
fit_2pl <- function(X, nq = 61, start = NULL) {
  X <- as.matrix(X); J <- ncol(X); Q <- .quad(nq)
  if (anyNA(X)) stop("missing responses are not supported in this version")
  if (is.null(start)) {
    p <- pmin(pmax(colMeans(X), 0.02), 0.98)
    start <- c(rep(1, J), qlogis(p))
  }
  fn <- function(par) -.group_ll(X, par[1:J], par[J + 1:J], 0, 1, Q)$ll
  gr <- function(par) {
    g <- .group_ll(X, par[1:J], par[J + 1:J], 0, 1, Q)
    -c(colSums(g$th * g$resid), colSums(g$resid))
  }
  opt <- optim(start, fn, gr, method = "BFGS",
               control = list(maxit = 500, reltol = 1e-10))
  H <- optimHess(opt$par, fn, gr)
  V <- tryCatch(solve(H), error = function(e) matrix(NA, 2 * J, 2 * J))
  .as_ab(opt$par[1:J], opt$par[J + 1:J], V, J, colnames(X),
         converged = opt$convergence == 0, loglik = -opt$value)
}

.as_ab <- function(a, d, V, J, nms, converged, loglik) {
  b <- -d / a
  pars <- matrix(NA, J, 5, dimnames = list(nms, c("a", "b", "se(a)", "se(b)", "cov(a,b)")))
  for (j in seq_len(J)) {
    idx <- c(j, J + j)
    Vj <- V[idx, idx]
    G <- rbind(c(1, 0), c(d[j] / a[j]^2, -1 / a[j]))       # d(a,b)/d(a,d)
    Vab <- G %*% Vj %*% t(G)
    pars[j, ] <- c(a[j], b[j], sqrt(Vab[1, 1]), sqrt(Vab[2, 2]), Vab[1, 2])
  }
  list(pars = pars, a = a, d = d, b = b, vcov = V,
       converged = converged, loglik = loglik)
}

#' Concurrent two-group 2PL with common item parameters (the no-DIF model)
#'
#' The reference group has ability N(0, 1); the focal mean and SD are estimated.
#' @param group vector of 0 (reference) and 1 (focal).
fit_2pl_mg <- function(X, group, nq = 61) {
  X <- as.matrix(X); J <- ncol(X); Q <- .quad(nq)
  g <- .check_group(group, nrow(X))
  XR <- X[g == 0, , drop = FALSE]; XF <- X[g == 1, , drop = FALSE]
  p <- pmin(pmax(colMeans(X), 0.02), 0.98)
  start <- c(rep(1, J), qlogis(p), 0, 0)
  unpack <- function(par) list(a = par[1:J], d = par[J + 1:J],
                               mu = par[2 * J + 1], s = exp(par[2 * J + 2]))
  fn <- function(par) {
    u <- unpack(par)
    -(.group_ll(XR, u$a, u$d, 0, 1, Q)$ll + .group_ll(XF, u$a, u$d, u$mu, u$s, Q)$ll)
  }
  gr <- function(par) {
    u <- unpack(par)
    gR <- .group_ll(XR, u$a, u$d, 0, 1, Q)
    gF <- .group_ll(XF, u$a, u$d, u$mu, u$s, Q)
    ga <- colSums(gR$th * gR$resid) + colSums(gF$th * gF$resid)
    gd <- colSums(gR$resid) + colSums(gF$resid)
    tmp <- gF$resid %*% u$a                                 # K x 1
    gmu <- sum(tmp)
    gls <- sum(tmp * Q$q) * u$s
    -c(ga, gd, gmu, gls)
  }
  opt <- optim(start, fn, gr, method = "BFGS",
               control = list(maxit = 1000, reltol = 1e-10))
  u <- unpack(opt$par)
  list(a = u$a, d = u$d, b = -u$d / u$a, mu_focal = u$mu, sd_focal = u$s,
       nR = nrow(XR), nF = nrow(XF), items = colnames(X),
       converged = opt$convergence == 0, loglik = -opt$value)
}

#' Simulate two-group 2PL responses
#'
#' @param shift_b optional vector of focal-group shifts in b (uniform DIF).
#' @param ratio_a optional vector of focal/reference ratios in a (non-uniform DIF).
sim_2pl <- function(a, b, nR, nF, mu_focal = 0, sd_focal = 1,
                    shift_b = 0, ratio_a = 1) {
  J <- length(a)
  shift_b <- rep_len(shift_b, J); ratio_a <- rep_len(ratio_a, J)
  thR <- rnorm(nR); thF <- rnorm(nF, mu_focal, sd_focal)
  PR <- if (nR > 0) plogis(outer(thR, a) - matrix(a * b, nR, J, byrow = TRUE)) else numeric(0)
  aF <- a * ratio_a; bF <- b + shift_b
  PF <- if (nF > 0) plogis(outer(thF, aF) - matrix(aF * bF, nF, J, byrow = TRUE)) else numeric(0)
  X <- rbind(matrix(rbinom(nR * J, 1, PR), nR, J), matrix(rbinom(nF * J, 1, PF), nF, J))
  colnames(X) <- if (is.null(names(a))) paste0("I", seq_len(J)) else names(a)
  list(X = X, group = c(rep(0L, nR), rep(1L, nF)))
}

.check_group <- function(group, n) {
  if (length(group) != n) stop("group must have one entry per person")
  u <- sort(unique(group))
  if (!all(u %in% c(0, 1)) || length(u) != 2)
    stop("group must be coded 0 (reference) and 1 (focal)")
  as.integer(group)
}
