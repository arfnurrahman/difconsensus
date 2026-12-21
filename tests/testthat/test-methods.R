set.seed(11)
a0 <- c(0.8, 1.2, 1.5, 0.9, 1.1, 1.3, 0.7, 1.0, 1.4, 1.2)
b0 <- c(-1.2, -0.6, -0.2, 0, 0.3, 0.6, 1.0, -0.8, 0.4, 1.3)
sm <- sim_2pl(a0, b0, 300, 250, mu_focal = 0.3)

test_that("Mantel-Haenszel matches stats::mantelhaen.test", {
  mh <- dif_mh(sm$X, sm$group)
  s <- rowSums(sm$X)
  for (j in c(1, 5, 10)) {
    tab <- table(factor(sm$group, levels = 0:1), factor(sm$X[, j], levels = 1:0), s)
    tab <- tab[, , apply(tab, 3, sum) > 1, drop = FALSE]
    mt <- mantelhaen.test(tab)
    expect_equal(unname(mh$stat[j]), unname(mt$statistic), tolerance = 1e-8)
    expect_equal(unname(mh$alphaMH[j]), unname(mt$estimate), tolerance = 1e-8)
  }
})

test_that("2PL marginal likelihood agrees with numerical integration", {
  X <- sm$X[sm$group == 0, ][1:60, ]
  f <- fit_2pl(X)
  ll <- sum(log(apply(X, 1, function(x) integrate(function(t)
    sapply(t, function(tt) { p <- plogis(f$a * tt + f$d); prod(p^x * (1 - p)^(1 - x)) }) *
      dnorm(t), -Inf, Inf, rel.tol = 1e-10)$value)))
  expect_equal(f$loglik, ll, tolerance = 1e-5)
})

test_that("2PL recovers parameters in a large sample", {
  big <- sim_2pl(a0, b0, 20000, 0)
  f <- fit_2pl(big$X)
  expect_lt(max(abs(f$b - b0)), 0.1)
  expect_lt(max(abs(f$a - a0)), 0.15)
})

test_that("two-group model recovers focal mean and SD", {
  big <- sim_2pl(a0, b0, 8000, 8000, mu_focal = 0.5, sd_focal = 1.2)
  mg <- fit_2pl_mg(big$X, big$group)
  expect_lt(abs(mg$mu_focal - 0.5), 0.08)
  expect_lt(abs(mg$sd_focal - 1.2), 0.08)
})

test_that("Raju closed-form area equals the numerical area between linked ICCs", {
  g <- sm$group; fits <- list(R = fit_2pl(sm$X[g == 0, ]), F = fit_2pl(sm$X[g == 1, ]))
  mF <- difconsensus:::.link_ms(fits$R$pars, fits$F$pars, seq_along(a0))
  ra <- dif_raju(sm$X, g, fits = fits)
  num <- sapply(seq_along(a0), function(j) integrate(function(t)
    abs(plogis(mF[j, 1] * (t - mF[j, 2])) - plogis(fits$R$pars[j, 1] * (t - fits$R$pars[j, 2]))),
    -Inf, Inf, subdivisions = 2000)$value)
  expect_equal(abs(ra$H), num, tolerance = 1e-4)
})

test_that("linking recovers a known transformation", {
  mR <- cbind(a = a0, b = b0, "se(a)" = 0.1, "se(b)" = 0.1, "cov(a,b)" = 0)
  A <- 1.3; B <- -0.4
  mF <- mR; mF[, "a"] <- a0 * A; mF[, "b"] <- (b0 - B) / A
  for (lk in c("mean-sigma", "stocking-lord")) {
    out <- difconsensus:::.link(mR, mF, seq_along(a0), lk)
    expect_equal(unname(out[, "b"]), b0, tolerance = 1e-5)
    expect_equal(unname(out[, "a"]), a0, tolerance = 1e-5)
  }
})

test_that("strong uniform DIF is detected by all three methods", {
  set.seed(5)
  s <- sim_2pl(a0, b0, 1500, 1500, shift_b = c(0, 0, 0, 1.2, rep(0, 6)))
  scr <- dif_screen(s$X, s$group, nq = 31, link = "stocking-lord")
  expect_equal(unname(scr$count[4]), 3)
})
