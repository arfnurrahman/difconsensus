# Single DIF detection methods for dichotomous items.
# group: 0 = reference, 1 = focal. Positive Delta-MH and positive b shift
# (focal minus reference) follow the conventions documented in each function.

#' Mantel-Haenszel DIF statistic (matching on the anchor total score)
#'
#' @param anchor indices of items used to form the matching score; the studied
#'   item is always added to it, as in difR::difMH.
#' @return data frame with MH chi-square (continuity corrected), p, alphaMH,
#'   deltaMH = -2.35 log(alphaMH) and the ETS A/B/C label.
#'   alphaMH > 1 (deltaMH < 0) means the item favours the reference group.
dif_mh <- function(X, group, anchor = seq_len(ncol(X)), correct = TRUE) {
  X <- as.matrix(X); g <- .check_group(group, nrow(X)); J <- ncol(X)
  out <- matrix(NA_real_, J, 4, dimnames = list(colnames(X),
                c("stat", "p", "alphaMH", "deltaMH")))
  for (j in seq_len(J)) {
    items <- union(anchor, j)
    s <- rowSums(X[, items, drop = FALSE])
    y <- X[, j]
    A  <- tapply(y * (g == 0), s, sum); B <- tapply((1 - y) * (g == 0), s, sum)
    C  <- tapply(y * (g == 1), s, sum); D <- tapply((1 - y) * (g == 1), s, sum)
    Tt <- A + B + C + D
    keep <- Tt > 1
    A <- A[keep]; B <- B[keep]; C <- C[keep]; D <- D[keep]; Tt <- Tt[keep]
    nR <- A + B; nF <- C + D; m1 <- A + C; m0 <- B + D
    EA <- nR * m1 / Tt
    VA <- nR * nF * m1 * m0 / (Tt^2 * (Tt - 1))
    dev <- abs(sum(A - EA)) - if (correct) 0.5 else 0
    stat <- dev^2 / sum(VA)
    alpha <- sum(A * D / Tt) / sum(B * C / Tt)
    out[j, ] <- c(stat, pchisq(stat, 1, lower.tail = FALSE), alpha, -2.35 * log(alpha))
  }
  out <- as.data.frame(out)
  out$ETS <- cut(abs(out$deltaMH), c(-Inf, 1, 1.5, Inf), right = FALSE,
                 labels = c("A", "B", "C"))
  out
}

# Mean-sigma linking of the focal calibration onto the reference scale using
# anchor items (identical to difR::itemRescale for the 2PL).
.link_ms <- function(mR, mF, anchor) {
  A <- sd(mR[anchor, "b"]) / sd(mF[anchor, "b"])
  B <- mean(mR[anchor, "b"]) - A * mean(mF[anchor, "b"])
  out <- mF
  out[, "a"] <- mF[, "a"] / A
  out[, "b"] <- A * mF[, "b"] + B
  out[, "se(a)"] <- mF[, "se(a)"] / A
  out[, "se(b)"] <- mF[, "se(b)"] * A
  out
}

# Stocking-Lord test characteristic curve linking (robust to items with
# extreme, poorly estimated difficulties).
.link_sl <- function(mR, mF, anchor) {
  th <- seq(-4, 4, length.out = 41); w <- dnorm(th); w <- w / sum(w)
  aR <- mR[anchor, "a"]; bR <- mR[anchor, "b"]; aF <- mF[anchor, "a"]; bF <- mF[anchor, "b"]
  tccR <- rowSums(plogis(outer(th, aR) - matrix(aR * bR, length(th), length(aR), byrow = TRUE)))
  crit <- function(p) {
    A <- exp(p[1]); B <- p[2]; a <- aF / A; b <- A * bF + B
    tccF <- rowSums(plogis(outer(th, a) - matrix(a * b, length(th), length(a), byrow = TRUE)))
    sum(w * (tccR - tccF)^2)
  }
  o <- optim(c(0, 0), crit, method = "BFGS", control = list(reltol = 1e-12))
  A <- exp(o$par[1]); B <- o$par[2]
  out <- mF
  out[, "a"] <- mF[, "a"] / A
  out[, "b"] <- A * mF[, "b"] + B
  out[, "se(a)"] <- mF[, "se(a)"] / A
  out[, "se(b)"] <- mF[, "se(b)"] * A
  out
}

.link <- function(mR, mF, anchor, link) switch(link,
  "mean-sigma" = .link_ms(mR, mF, anchor),
  "stocking-lord" = .link_sl(mR, mF, anchor),
  stop("unknown linking method"))

.separate_fits <- function(X, g, nq = 61) {
  list(R = fit_2pl(X[g == 0, , drop = FALSE], nq = nq),
       F = fit_2pl(X[g == 1, , drop = FALSE], nq = nq))
}

#' Lord's chi-square test for the 2PL (separate calibration + mean-sigma linking)
#'
#' @param fits optional result of separate calibrations (to share with Raju).
#' @param link "mean-sigma" (as in difR) or "stocking-lord".
#' @return data frame with chi-square (df = 2), p and the linked b difference
#'   (focal minus reference; positive = harder for the focal group).
dif_lord <- function(X, group, anchor = seq_len(ncol(X)), fits = NULL, nq = 61,
                     link = "mean-sigma") {
  X <- as.matrix(X); g <- .check_group(group, nrow(X))
  if (is.null(fits)) fits <- .separate_fits(X, g, nq)
  mR <- fits$R$pars; mF <- .link(mR, fits$F$pars, anchor, link)
  J <- ncol(X); stat <- numeric(J)
  for (j in seq_len(J)) {
    v <- mR[j, c("a", "b")] - mF[j, c("a", "b")]
    S <- matrix(c(mR[j, 3]^2, mR[j, 5], mR[j, 5], mR[j, 4]^2), 2) +
         matrix(c(mF[j, 3]^2, mF[j, 5], mF[j, 5], mF[j, 4]^2), 2)
    stat[j] <- tryCatch(drop(t(v) %*% solve(S, v)), error = function(e) NA_real_)
  }
  data.frame(stat = stat, p = pchisq(stat, 2, lower.tail = FALSE),
             diff_b = mF[, "b"] - mR[, "b"], ratio_a = mF[, "a"] / mR[, "a"],
             row.names = colnames(X))
}

#' Raju's unsigned area measure for the 2PL with its Z test
#'
#' Uses the closed-form unsigned area and delta-method SE of Raju (1990), as in
#' difR::RajuZ (signed = FALSE).
dif_raju <- function(X, group, anchor = seq_len(ncol(X)), fits = NULL, nq = 61,
                     link = "mean-sigma") {
  X <- as.matrix(X); g <- .check_group(group, nrow(X))
  if (is.null(fits)) fits <- .separate_fits(X, g, nq)
  mR <- fits$R$pars; mF <- .link(mR, fits$F$pars, anchor, link)
  J <- ncol(X); res <- matrix(NA_real_, J, 3, dimnames = list(colnames(X), c("H", "sH", "Z")))
  for (i in seq_len(J)) {
    aF <- mF[i, 1]; aR <- mR[i, 1]; bF <- mF[i, 2]; bR <- mR[i, 2]
    Y <- aF * aR * (bF - bR) / (aF - aR)
    if (!is.finite(exp(Y))) {
      H <- -(bF - bR); BF <- -1; BR <- 1; AF <- AR <- 0
    } else {
      H <- 2 * (aF - aR) * log(1 + exp(Y)) / (aF * aR) - (bF - bR)
      BF <- 1 - 2 * exp(Y) / (1 + exp(Y)); BR <- -BF
      AF <- 2 * (Y * exp(Y) / (1 + exp(Y)) - log(1 + exp(Y))) / aF^2
      AR <- -aF^2 * AF / aR^2
    }
    v <- BF^2 * mF[i, 4]^2 + BR^2 * mR[i, 4]^2 + AF^2 * mF[i, 3]^2 + AR^2 * mR[i, 3]^2 +
         2 * BF * AF * mF[i, 5] + 2 * BR * AR * mR[i, 5]
    res[i, ] <- c(H, sqrt(v), H / sqrt(v))
  }
  res <- as.data.frame(res)
  res$p <- 2 * pnorm(-abs(res$Z))
  res
}
