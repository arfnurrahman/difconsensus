\name{dif_example}
\alias{dif_example}
\docType{data}
\title{Synthetic Example Responses With One DIF Item}
\description{
Simulated (not real) responses of 451 examinees to 15 dichotomous items:
254 in the reference group (\code{group = 0}) and 197 in the focal group
(\code{group = 1}). The design and item parameters mimic the financial
literacy test analysed in the accompanying article, but no real response is
included. Item I10 has uniform DIF of 0.8 logits (harder for the focal group);
all other items are DIF-free.
}
\usage{dif_example}
\format{A data frame with 451 rows and 16 columns: \code{I1}--\code{I15}
(0/1 responses) and \code{group} (0 = reference, 1 = focal).}
\source{
Generated with
\preformatted{
a <- c(1.20, 1.53, 1.08, 1.17, 1.30, 0.81, 1.01, 1.35, 0.30, 0.83,
       1.26, 1.45, 1.44, 0.43, 0.62)
b <- c(-1.05, -0.69, -0.01, -0.68, -0.26, -0.26, -0.43, 0.40, 0.98, 0.85,
       -0.62, -0.40, -0.77, 0.80, 1.05)
names(a) <- names(b) <- paste0("I", 1:15)
set.seed(2026)
s <- sim_2pl(a, b, nR = 254, nF = 197, mu_focal = 0.02, sd_focal = 1.02,
             shift_b = c(rep(0, 9), 0.8, rep(0, 5)))
dif_example <- data.frame(s$X, group = s$group)
}
}
\examples{
scr <- dif_screen(dif_example[, 1:15], dif_example$group, nq = 21,
                  link = "stocking-lord")
scr
}
\keyword{datasets}
