# Data file data/data_UAS_DIF.csv is not distributed with the package; obtain it from the authors.
library(difconsensus)
d <- read.csv("data/data_UAS_DIF.csv"); X <- as.matrix(d[,1:15]); g <- as.integer(d$gender==2)
res <- readRDS("work/results.rds")
res$cal  <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 2026, nq = 31)
res$calU <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 2027, nq = 31, p.adjust = "none")
saveRDS(res, "work/results.rds"); cat("done\n")
