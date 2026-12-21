# Calibration of single-method and k-of-m consensus rules by parametric bootstrap
# from the fitted no-DIF (common item parameters) two-group 2PL model.

.replicate_screen <- function(gen, settings, shift_b = 0, ratio_a = 1) {
  s <- sim_2pl(gen$a, gen$b, gen$nR, gen$nF, gen$mu_focal, gen$sd_focal,
               shift_b = shift_b, ratio_a = ratio_a)
  colnames(s$X) <- gen$items
  out <- tryCatch(
    do.call(dif_screen, c(list(X = s$X, group = s$group), settings)),
    error = function(e) NULL)
  if (is.null(out) || !out$converged || anyNA(out$p.adj)) return(NULL)
  praw <- sapply(out$methods, function(m) out$results[[m]]$p)
  list(flags = out$flags, p = praw)
}

.run_reps <- function(B, FUN, cores) {
  if (cores > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(B), function(i) FUN(), mc.cores = cores,
                       mc.set.seed = TRUE)
  } else lapply(seq_len(B), function(i) FUN())
}

# P(at least k successes) for independent Bernoulli(p) (Poisson-binomial)
.pbinom_poisson <- function(p, k) {
  f <- 1
  for (pi in p) f <- c(f * (1 - pi), 0) + c(0, f * pi)
  if (k <= 0) return(1)
  sum(f[(k + 1):length(f)])
}

#' Calibrate DIF consensus rules for the observed design
#'
#' @param X,group responses and 0/1 group indicator.
#' @param B number of bootstrap replicates.
#' @param cores number of cores (forked, Unix only).
#' @param seed optional seed (uses the L'Ecuyer-CMRG generator so that
#'   results are reproducible with several cores).
#' @param ... passed to dif_screen (methods, alpha, p.adjust, purify, nq).
#' @return object of class "consensus_calibration".
consensus_calibrate <- function(X, group, B = 500, cores = 1, seed = NULL, ...) {
  X <- as.matrix(X); g <- .check_group(group, nrow(X))
  if (is.null(colnames(X))) colnames(X) <- paste0("I", seq_len(ncol(X)))
  settings <- list(...)
  observed <- do.call(dif_screen, c(list(X = X, group = g), settings))
  settings$methods <- observed$methods
  gen <- fit_2pl_mg(X, g)
  if (!gen$converged) warning("the no-DIF generating model did not converge")
  if (!is.null(seed)) { RNGkind("L'Ecuyer-CMRG"); set.seed(seed) }
  t0 <- proc.time()[3]
  reps <- .run_reps(B, function() .replicate_screen(gen, settings), cores)
  ok <- !vapply(reps, is.null, logical(1))
  F <- simplify2array(lapply(reps[ok], `[[`, "flags"))   # J x M x B'
  P <- simplify2array(lapply(reps[ok], `[[`, "p"))
  if (length(dim(F)) == 2) {
    F <- array(F, c(dim(F), 1), dimnames = c(dimnames(F), list(NULL)))
    P <- array(P, c(dim(P), 1), dimnames = c(dimnames(P), list(NULL)))
  }
  alpha <- observed$alpha
  Bok <- dim(F)[3]; J <- dim(F)[1]; M <- dim(F)[2]
  counts <- apply(F, c(1, 3), sum)                     # J x B'
  rate_item <- apply(F, c(1, 2), mean)                 # J x M
  rule_item <- sapply(seq_len(M), function(k) rowMeans(counts >= k))
  colnames(rule_item) <- paste0(">=", seq_len(M), "/", M)
  rownames(rule_item) <- gen$items
  rule_test <- sapply(seq_len(M), function(k) mean(apply(counts >= k, 2, any)))
  names(rule_test) <- colnames(rule_item)
  method_test <- apply(apply(F, c(2, 3), any), 1, mean)
  indep_item <- t(apply(rate_item, 1, function(p)
    sapply(seq_len(M), function(k) .pbinom_poisson(p, k))))
  dimnames(indep_item) <- dimnames(rule_item)
  flat <- apply(F, 2, c)
  phi <- suppressWarnings(cor(flat))
  obs_count <- observed$count
  p_agree <- vapply(seq_len(J), function(j) {
    if (obs_count[j] == 0) return(1)
    (1 + sum(counts[j, ] >= obs_count[j])) / (Bok + 1)
  }, numeric(1))
  names(p_agree) <- gen$items
  # number of items reaching each agreement level, observed vs null
  n_k_null <- sapply(seq_len(M), function(k) colSums(counts >= k))
  n_k_obs <- sapply(seq_len(M), function(k) sum(obs_count >= k))
  p_nk <- sapply(seq_len(M), function(k)
    if (n_k_obs[k] == 0) 1 else (1 + sum(n_k_null[, k] >= n_k_obs[k])) / (Bok + 1))
  names(n_k_obs) <- names(p_nk) <- colnames(rule_item)
  # calibrated nominal levels: item-wise and familywise (single-step min-p)
  meth <- dimnames(F)[[2]]
  alpha_item <- sapply(seq_len(M), function(m) unname(quantile(P[, m, ], alpha, type = 1)))
  alpha_test <- sapply(seq_len(M), function(m) unname(quantile(apply(P[, m, , drop = FALSE], 3, min), alpha, type = 1)))
  names(alpha_item) <- names(alpha_test) <- meth
  p_obs <- sapply(meth, function(m) observed$results[[m]]$p)
  p_fw <- sapply(seq_len(M), function(m) {
    mins <- apply(P[, m, , drop = FALSE], 3, min)
    sapply(p_obs[, m], function(pp) (1 + sum(mins <= pp)) / (Bok + 1))
  })
  dimnames(p_fw) <- list(gen$items, meth)
  structure(list(observed = observed, generating = gen, settings = settings,
                 B = B, B_used = Bok, rate_item = rate_item, rule_item = rule_item,
                 rule_test = rule_test, method_test = method_test,
                 indep_item = indep_item, phi = phi, p_agree = p_agree,
                 counts = counts, n_k_obs = n_k_obs, n_k_null = n_k_null,
                 p_nk = p_nk, alpha_item = alpha_item, alpha_test = alpha_test,
                 p_raw = p_obs, p_fw = p_fw, flags_fw = p_fw < alpha,
                 elapsed = unname(proc.time()[3] - t0)),
            class = "consensus_calibration")
}

summary.consensus_calibration <- function(object, ...) {
  M <- length(object$settings$methods)
  data.frame(
    observed_agree = paste0(object$observed$count, "/", M),
    p_agree = round(object$p_agree, 4),
    round(object$rate_item, 4),
    setNames(as.data.frame(round(object$p_fw, 4)), paste0("p.fw.", colnames(object$p_fw))),
    round(object$rule_item, 4),
    check.names = FALSE)
}

print.consensus_calibration <- function(x, digits = 3, ...) {
  M <- length(x$settings$methods)
  cat("Consensus calibration:", x$B_used, "of", x$B, "bootstrap replicates used",
      sprintf("(%.1f s)\n", x$elapsed))
  cat("Generating no-DIF model: focal mean =", round(x$generating$mu_focal, 3),
      ", focal SD =", round(x$generating$sd_focal, 3), "\n\n")
  cat("Test-level false-flag rate (any item flagged):\n")
  print(round(c(x$method_test, x$rule_test), digits))
  cat("\nAverage item-level false-flag rate: observed dependence vs independence\n")
  print(round(rbind(calibrated = colMeans(x$rule_item),
                    if_independent = colMeans(x$indep_item)), digits))
  cat("\nCorrelation of method flags under no DIF:\n")
  print(round(x$phi, digits))
  cat("\nNumber of items reaching each agreement level (observed, bootstrap p):\n")
  print(rbind(observed = x$n_k_obs, p = round(x$p_nk, digits)))
  cat("\nCalibrated nominal p-value thresholds (item-wise, familywise):\n")
  print(round(rbind(item = x$alpha_item, familywise = x$alpha_test), 4))
  cat("\nItems with any observed flag:\n")
  s <- summary(x)
  print(s[x$observed$count > 0, c("observed_agree", "p_agree"), drop = FALSE])
  invisible(x)
}
