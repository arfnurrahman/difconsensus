\name{dif_mh}
\alias{dif_mh}
\alias{dif_lord}
\alias{dif_raju}
\title{Single DIF Detection Methods}
\description{
\code{dif_mh}: Mantel-Haenszel chi-square (continuity corrected) matching on the
anchor total score, with alphaMH, deltaMH = -2.35 log(alphaMH) and the ETS
A/B/C label (alphaMH > 1 favours the reference group).
\code{dif_lord}: Lord's chi-square (df = 2) from separate 2PL calibrations linked
to the reference scale.
\code{dif_raju}: Raju's unsigned area for the 2PL with its Z test.
}
\usage{
dif_mh(X, group, anchor = seq_len(ncol(X)), correct = TRUE)
dif_lord(X, group, anchor = seq_len(ncol(X)), fits = NULL, nq = 61,
         link = "mean-sigma")
dif_raju(X, group, anchor = seq_len(ncol(X)), fits = NULL, nq = 61,
         link = "mean-sigma")
}
\arguments{
\item{X}{0/1 response matrix.}
\item{group}{vector coded 0 (reference) and 1 (focal).}
\item{anchor}{indices of anchor items (matching score for MH; linking items for Lord and Raju).}
\item{correct}{continuity correction for MH.}
\item{fits}{optional list with separate calibrations \code{R} and \code{F} from \code{\link{fit_2pl}}.}
\item{nq}{number of quadrature points.}
\item{link}{\code{"mean-sigma"} (as in difR) or \code{"stocking-lord"}.}
}
\value{A data frame with one row per item, including \code{stat} and \code{p}.}
\examples{
set.seed(2)
s <- sim_2pl(c(1, 1.2, 0.8, 1.5, 1), c(-1, 0, 0.5, 1, -0.5), 400, 400,
             shift_b = c(0, 0, 0, 0, 1))
dif_mh(s$X, s$group)
}
