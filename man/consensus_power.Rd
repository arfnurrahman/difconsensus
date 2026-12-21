\name{consensus_power}
\alias{consensus_power}
\alias{print.consensus_power}
\title{Power and Minimum Detectable DIF of Each Rule}
\description{
Adds DIF of size \code{delta} (focal-minus-reference shift in difficulty, and
optionally a ratio in discrimination) to one item of the calibrated no-DIF model
and records how often each method and each k-of-m rule flags it. The minimum
detectable DIF is the smallest \code{delta} with power at least \code{target},
by linear interpolation.
}
\usage{
consensus_power(calib, item, delta = c(0.25, 0.5, 0.75, 1, 1.5),
                ratio_a = 1, B = 200, target = 0.8, cores = 1, seed = NULL)
\method{print}{consensus_power}(x, digits = 3, ...)
}
\arguments{
\item{calib}{a \code{consensus_calibration} object.}
\item{item}{item name or index.}
\item{delta}{shifts in difficulty (logits).}
\item{ratio_a}{focal/reference ratio of the item's discrimination.}
\item{B}{replicates per value of \code{delta}.}
\item{target}{power that defines the minimum detectable DIF.}
\item{cores, seed}{as in \code{\link{consensus_calibrate}}.}
\item{x}{a \code{consensus_power} object.}
\item{digits}{digits to print.}
\item{...}{ignored.}
}
\value{An object of class \code{consensus_power} with the power table and the
minimum detectable DIF of each rule.}
\examples{
\donttest{
set.seed(5)
s <- sim_2pl(c(1, 1.2, 0.8, 1.5, 1, 0.9), c(-1, 0, 0.5, 1, -0.5, 0.2), 300, 300)
cal <- consensus_calibrate(s$X, s$group, B = 5, seed = 1, nq = 21)
consensus_power(cal, 3, delta = c(0.5, 1.5), B = 20, seed = 2)
}
}
