\name{consensus_calibrate}
\alias{consensus_calibrate}
\alias{print.consensus_calibration}
\alias{summary.consensus_calibration}
\title{Calibrate Single-Method and Consensus DIF Rules by Parametric Bootstrap}
\description{
Fits the no-DIF two-group 2PL model to the data, simulates \code{B} data sets with
the observed group sizes and estimated ability distributions, repeats the whole
screening pipeline on each and summarizes how often each method and each
"at least k of m methods" rule flags an item when no item has DIF.
}
\usage{
consensus_calibrate(X, group, B = 500, cores = 1, seed = NULL, ...)
\method{print}{consensus_calibration}(x, digits = 3, ...)
\method{summary}{consensus_calibration}(object, ...)
}
\arguments{
\item{X}{0/1 response matrix.}
\item{group}{vector coded 0 (reference) and 1 (focal).}
\item{B}{number of bootstrap replicates.}
\item{cores}{number of forked processes (Unix only).}
\item{seed}{optional seed; the L'Ecuyer-CMRG generator is used so that results
are reproducible with several cores.}
\item{...}{passed to \code{\link{dif_screen}}; for print, ignored.}
\item{x, object}{a \code{consensus_calibration} object.}
\item{digits}{digits to print.}
}
\value{
An object of class \code{consensus_calibration}, including:
\item{rate_item}{per-item false-flag rate of each method.}
\item{rule_item, rule_test}{per-item and test-level (any item) false-flag rates of each k-of-m rule.}
\item{indep_item}{the same rates if the methods were independent.}
\item{phi}{correlation of method flags under no DIF.}
\item{p_agree}{bootstrap p-value of the observed number of agreeing methods per item.}
\item{n_k_obs, p_nk}{observed number of items reaching each agreement level and its p-value.}
\item{alpha_item, alpha_test}{calibrated nominal p-value thresholds, item-wise and familywise (single-step min-p).}
\item{p_fw}{familywise-calibrated p-values of each method for each item.}
}
\examples{
\donttest{
set.seed(4)
s <- sim_2pl(c(1, 1.2, 0.8, 1.5, 1, 0.9), c(-1, 0, 0.5, 1, -0.5, 0.2), 200, 200)
cal <- consensus_calibrate(s$X, s$group, B = 20, seed = 1, nq = 21,
                           p.adjust = "none")
cal
}
}
