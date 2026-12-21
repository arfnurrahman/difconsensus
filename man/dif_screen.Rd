\name{dif_screen}
\alias{dif_screen}
\alias{print.dif_screen}
\title{Screen Items with Several DIF Methods}
\description{
Runs the selected methods on the same data, adjusts p-values across items within
each method, flags items and counts how many methods agree.
}
\usage{
dif_screen(X, group, methods = c("MH", "Lord", "Raju"), alpha = 0.05,
           p.adjust = "holm", purify = FALSE, nrIter = 10, nq = 61,
           link = "mean-sigma")
\method{print}{dif_screen}(x, digits = 3, ...)
}
\arguments{
\item{X}{0/1 response matrix.}
\item{group}{vector coded 0 (reference) and 1 (focal).}
\item{methods}{any of \code{"MH"}, \code{"Lord"}, \code{"Raju"}.}
\item{alpha}{significance level.}
\item{p.adjust}{adjustment across items within each method (see \code{\link[stats]{p.adjust}}).}
\item{purify}{logical; iterative anchor purification, separately for each method.}
\item{nrIter}{maximum number of purification iterations.}
\item{nq}{number of quadrature points.}
\item{link}{\code{"mean-sigma"} or \code{"stocking-lord"}.}
\item{x}{a \code{dif_screen} object.}
\item{digits}{digits to print.}
\item{...}{ignored.}
}
\value{An object of class \code{dif_screen} with per-method results, adjusted
p-values, flags and the agreement count per item.}
\examples{
set.seed(3)
s <- sim_2pl(c(1, 1.2, 0.8, 1.5, 1, 0.9), c(-1, 0, 0.5, 1, -0.5, 0.2), 400, 400)
dif_screen(s$X, s$group, nq = 21)
}
