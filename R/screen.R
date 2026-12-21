.method_names <- c("MH", "Lord", "Raju")

#' Screen items with several DIF methods and count how many agree
#'
#' @param methods any of "MH", "Lord", "Raju".
#' @param p.adjust multiplicity adjustment across items within each method
#'   (any method of stats::p.adjust; "none" for none).
#' @param purify logical; iterative anchor purification, done separately for each
#'   method (items flagged by a method are removed from its matching score or
#'   linking anchor), as in difR.
#' @return object of class "dif_screen".
dif_screen <- function(X, group, methods = c("MH", "Lord", "Raju"), alpha = 0.05,
                       p.adjust = "holm", purify = FALSE, nrIter = 10, nq = 61,
                       link = "mean-sigma") {
  link <- match.arg(link, c("mean-sigma", "stocking-lord"))
  X <- as.matrix(X); g <- .check_group(group, nrow(X)); J <- ncol(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("I", seq_len(J))
  methods <- match.arg(methods, .method_names, several.ok = TRUE)
  fits <- if (any(methods %in% c("Lord", "Raju"))) .separate_fits(X, g, nq) else NULL
  run <- function(m, anchor) switch(m,
    MH   = dif_mh(X, g, anchor),
    Lord = dif_lord(X, g, anchor, fits = fits, link = link),
    Raju = dif_raju(X, g, anchor, fits = fits, link = link))
  res <- list(); padj <- flags <- matrix(NA, J, length(methods),
              dimnames = list(colnames(X), methods))
  for (m in methods) {
    anchor <- seq_len(J); it <- 0
    repeat {
      r <- run(m, anchor)
      pa <- p.adjust(r$p, method = p.adjust)
      fl <- !is.na(pa) & pa < alpha
      if (!purify) break
      new_anchor <- which(!fl)
      it <- it + 1
      if (length(new_anchor) < 3 || identical(new_anchor, anchor) || it >= nrIter) break
      anchor <- new_anchor
    }
    r$p.adj <- pa; r$flag <- fl
    res[[m]] <- r; padj[, m] <- pa; flags[, m] <- fl
  }
  structure(list(results = res, p.adj = padj, flags = flags,
                 count = rowSums(flags), methods = methods, alpha = alpha,
                 p.adjust = p.adjust, purify = purify, link = link,
                 converged = if (is.null(fits)) TRUE else fits$R$converged && fits$F$converged,
                 n = c(reference = sum(g == 0), focal = sum(g == 1))),
            class = "dif_screen")
}

print.dif_screen <- function(x, digits = 3, ...) {
  cat("DIF screening:", paste(x$methods, collapse = ", "),
      "| adjustment:", x$p.adjust, "| alpha =", x$alpha,
      "| purification:", x$purify, "| linking:", x$link, "\n")
  cat("n reference =", x$n[1], ", n focal =", x$n[2], "\n\n")
  tab <- data.frame(round(x$p.adj, digits), agree = paste0(x$count, "/", length(x$methods)))
  names(tab)[seq_along(x$methods)] <- paste0("p.adj.", x$methods)
  print(tab)
  invisible(x)
}
