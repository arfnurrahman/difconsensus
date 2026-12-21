# Data file data/data_UAS_DIF.csv is not distributed with the package; obtain it from the authors.
library(difconsensus)
d <- read.csv("data/data_UAS_DIF.csv"); X <- as.matrix(d[,1:15]); g <- as.integer(d$gender==2)  # 1=female ref, 2=male focal
scr <- dif_screen(X, g, nq = 31); print(scr)
print(round(cbind(scr$results$MH[,1:4], scr$results$Lord[,c(1,2,3)], scr$results$Raju[,c(1,3,4)]),4)); print(scr$results$MH$ETS)
scrU <- dif_screen(X, g, nq = 31, p.adjust="none"); cat("\nUnadjusted flags:\n"); print(scrU$flags*1)
scrP <- dif_screen(X, g, nq = 31, purify=TRUE); cat("\nPurified holm flags:\n"); print(scrP$flags*1)
cal <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 2026, nq = 31)
print(cal); print(summary(cal))
calU <- consensus_calibrate(X, g, B = 1000, cores = 2, seed = 2027, nq = 31, p.adjust = "none")
print(calU); print(summary(calU))
saveRDS(list(scr=scr, scrU=scrU, scrP=scrP, cal=cal, calU=calU), "work/realdata.rds")
