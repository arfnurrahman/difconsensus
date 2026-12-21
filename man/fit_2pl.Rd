\name{fit_2pl}
\alias{fit_2pl}
\alias{fit_2pl_mg}
\alias{sim_2pl}
\title{Two-Parameter Logistic Model: Estimation and Simulation}
\description{
\code{fit_2pl} fits a single-group 2PL model by marginal maximum likelihood with
ability fixed to N(0, 1). \code{fit_2pl_mg} fits the two-group model with common
item parameters (the no-DIF model), reference ability N(0, 1) and a free focal
mean and SD. \code{sim_2pl} simulates two-group responses, optionally with
uniform (\code{shift_b}) or non-uniform (\code{ratio_a}) DIF in the focal group.
}
\usage{
fit_2pl(X, nq = 61, start = NULL)
fit_2pl_mg(X, group, nq = 61)
sim_2pl(a, b, nR, nF, mu_focal = 0, sd_focal = 1, shift_b = 0, ratio_a = 1)
}
\arguments{
\item{X}{0/1 response matrix (persons by items) without missing values.}
\item{group}{vector coded 0 (reference) and 1 (focal).}
\item{nq}{number of rectangular quadrature points on [-6, 6].}
\item{start}{optional starting values (slopes, then intercepts).}
\item{a, b}{item discriminations and difficulties.}
\item{nR, nF}{reference and focal sample sizes.}
\item{mu_focal, sd_focal}{focal ability mean and SD.}
\item{shift_b}{focal-minus-reference shift in difficulty, recycled over items.}
\item{ratio_a}{focal/reference ratio of discriminations, recycled over items.}
}
\value{
\code{fit_2pl}: a list with \code{pars} (a, b, their SEs and covariance),
\code{a}, \code{b}, \code{d}, \code{vcov}, \code{converged} and \code{loglik}.
\code{fit_2pl_mg}: a list with \code{a}, \code{b}, \code{mu_focal}, \code{sd_focal},
the group sizes and \code{converged}. \code{sim_2pl}: a list with \code{X} and \code{group}.
}
\examples{
set.seed(1)
s <- sim_2pl(a = c(1, 1.2, 0.8, 1.5), b = c(-1, 0, 0.5, 1), nR = 300, nF = 300)
fit_2pl(s$X[s$group == 0, ])$pars
}
