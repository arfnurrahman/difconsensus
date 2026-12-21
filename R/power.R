#' Power and minimum detectable DIF of each rule for one item
#'
#' Simulates from the calibration's no-DIF model with uniform DIF of size delta
#' added to the focal-group difficulty of the studied item (and, optionally,
#' a focal/reference ratio in its discrimination), then records how often each
#' single method and each k-of-m rule flags that item.
#'
#' @param calib a consensus_calibration object.
#' @param item item name or index.
#' @param delta vector of focal-minus-reference shifts in b (logits).
#' @param B replicates per delta.
#' @param target power used to define the minimum detectable DIF.
consensus_power <- function(calib, item, delta = c(0.25, 0.5, 0.75, 1, 1.5),
                            ratio_a = 1, B = 200, target = 0.8, cores = 1, seed = NULL) {
  gen <- calib$generating; settings <- calib$settings
  j <- if (is.character(item)) match(item, gen$items) else item
  if (is.na(j)) stop("unknown item")
  J <- length(gen$a); M <- length(settings$methods)
  if (!is.null(seed)) { RNGkind("L'Ecuyer-CMRG"); set.seed(seed) }
  rows <- lapply(delta, function(dl) {
    sb <- numeric(J); sb[j] <- dl
    ra <- rep(1, J); ra[j] <- ratio_a
    reps <- .run_reps(B, function() {
      f <- .replicate_screen(gen, settings, shift_b = sb, ratio_a = ra)
      if (is.null(f)) NULL else f$flags[j, ]
    }, cores)
    Fm <- do.call(rbind, reps[!vapply(reps, is.null, logical(1))])
    cnt <- rowSums(Fm)
    c(delta = dl, B_used = nrow(Fm), colMeans(Fm),
      setNames(sapply(seq_len(M), function(k) mean(cnt >= k)),
               paste0(">=", seq_len(M), "/", M)))
  })
  tab <- as.data.frame(do.call(rbind, rows))
  rules <- setdiff(names(tab), c("delta", "B_used"))
  mdd <- sapply(rules, function(r) {
    y <- tab[[r]]; x <- tab$delta
    if (max(y) < target) return(NA_real_)
    i <- which(y >= target)[1]
    if (i == 1) return(x[1])
    approx(y[(i - 1):i], x[(i - 1):i], xout = target, ties = "ordered")$y
  })
  structure(list(item = gen$items[j], table = tab, mdd = mdd, target = target,
                 ratio_a = ratio_a), class = "consensus_power")
}

print.consensus_power <- function(x, digits = 3, ...) {
  cat("Power to flag item", x$item, "(uniform DIF of size delta on the b scale)\n")
  print(round(x$table, digits), row.names = FALSE)
  cat("\nMinimum detectable DIF at power", x$target, "(logits; NA = not reached):\n")
  print(round(x$mdd, digits))
  invisible(x)
}
