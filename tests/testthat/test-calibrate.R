test_that("calibration returns valid rates and is reproducible", {
  a0 <- c(0.8, 1.2, 1.5, 0.9, 1.1, 1.3); b0 <- c(-1, -0.4, 0, 0.3, 0.7, 1.1)
  set.seed(3); s <- sim_2pl(a0, b0, 150, 150)
  c1 <- consensus_calibrate(s$X, s$group, B = 8, seed = 9, nq = 21)
  c2 <- consensus_calibrate(s$X, s$group, B = 8, seed = 9, nq = 21)
  expect_equal(c1$rule_item, c2$rule_item)
  expect_true(all(c1$rule_item >= 0 & c1$rule_item <= 1))
  # rules are nested: >=k agreement can never be more frequent than >=k-1
  expect_true(all(apply(c1$rule_item, 1, function(r) all(diff(r) <= 0))))
  expect_true(all(c1$p_agree > 0 & c1$p_agree <= 1))
  expect_s3_class(c1, "consensus_calibration")
})

test_that("power increases with DIF size", {
  a0 <- c(0.8, 1.2, 1.5, 0.9, 1.1, 1.3); b0 <- c(-1, -0.4, 0, 0.3, 0.7, 1.1)
  set.seed(4); s <- sim_2pl(a0, b0, 300, 300)
  cal <- consensus_calibrate(s$X, s$group, B = 4, seed = 1, nq = 21, link = "stocking-lord")
  pw <- consensus_power(cal, 3, delta = c(0, 1.5), B = 20, seed = 2)
  expect_lt(pw$table[1, ">=1/3"], pw$table[2, ">=1/3"])
})

test_that("Poisson-binomial helper is exact", {
  p <- c(0.1, 0.2, 0.3)
  expect_equal(difconsensus:::.pbinom_poisson(p, 3), prod(p))
  expect_equal(difconsensus:::.pbinom_poisson(p, 1), 1 - prod(1 - p))
})
