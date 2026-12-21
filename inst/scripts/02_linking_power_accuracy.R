# Data file data/data_UAS_DIF.csv is not distributed with the package; obtain it from the authors.
library(difconsensus)
d <- read.csv("data/data_UAS_DIF.csv"); X <- as.matrix(d[,1:15]); g <- as.integer(d$gender==2)
res <- readRDS("work/realdata.rds")
t0 <- Sys.time()
res$calSL  <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 3001, nq = 31, link = "stocking-lord")
res$calSLU <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 3002, nq = 31, link = "stocking-lord", p.adjust = "none")
saveRDS(res, "work/results.rds"); cat("calibrations done", format(Sys.time()-t0), "\n")
dl <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5)
res$pow <- list(
  B4_SL  = consensus_power(res$calSL, "B4",  delta = dl, B = 200, cores = 2, seed = 41),
  B10_SL = consensus_power(res$calSL, "B10", delta = dl, B = 200, cores = 2, seed = 42),
  B4_MS  = consensus_power(res$cal,   "B4",  delta = dl, B = 200, cores = 2, seed = 43),
  B10_MS = consensus_power(res$cal,   "B10", delta = dl, B = 200, cores = 2, seed = 44))
saveRDS(res, "work/results.rds"); cat("power done", format(Sys.time()-t0), "\n")
# Calibration accuracy: truth = fitted no-DIF model; true rates = large MC (cal objects, B=1000).
gen <- res$cal$generating
acc <- function(link, truth, R = 20, B = 200, seed = 5000) {
  set.seed(seed)
  out <- lapply(seq_len(R), function(r) {
    s <- sim_2pl(gen$a, gen$b, gen$nR, gen$nF, gen$mu_focal, gen$sd_focal)
    colnames(s$X) <- gen$items
    cc <- consensus_calibrate(s$X, s$group, B = B, cores = 2, seed = seed + r, nq = 31, link = link, p.adjust = "none")
    c(method_test = cc$method_test, rule_test = cc$rule_test,
      item_mean = colMeans(cc$rule_item), method_item = colMeans(cc$rate_item))
  })
  pred <- do.call(rbind, out)
  true <- c(method_test = truth$method_test, rule_test = truth$rule_test,
            item_mean = colMeans(truth$rule_item), method_item = colMeans(truth$rate_item))
  list(pred = pred, true = true)
}
res$acc_MS <- acc("mean-sigma", res$calU)
saveRDS(res, "work/results.rds"); cat("acc MS done", format(Sys.time()-t0), "\n")
# truth for SL generated from the same gen model:
truthSL <- local({ set.seed(777)
  reps <- parallel::mclapply(1:1000, function(i) difconsensus:::.replicate_screen(gen, list(nq=31, link="stocking-lord", p.adjust="none", methods=c("MH","Lord","Raju"))), mc.cores=2)
  reps <- reps[!vapply(reps, is.null, TRUE)]
  F <- simplify2array(lapply(reps, `[[`, "flags")); cnt <- apply(F, c(1,3), sum)
  list(method_test = apply(apply(F, c(2,3), any), 1, mean),
       rule_test = sapply(1:3, function(k) mean(apply(cnt >= k, 2, any))),
       rule_item = sapply(1:3, function(k) rowMeans(cnt >= k)), rate_item = apply(F, c(1,2), mean)) })
res$truthSL <- truthSL
res$acc_SL <- acc("stocking-lord", truthSL, seed = 6000)
saveRDS(res, "work/results.rds"); cat("ALL DONE", format(Sys.time()-t0), "\n")
