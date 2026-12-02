# Usage: Rscript read_posterior.R output_dir
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
directory <- args[[1]]
fit <- readRDS(file.path(directory,"joint_fit.rds"))
beta <- fit$statistics$Mean$betas1
base <- unname(beta[["week_from_start"]])
delta <- unname(beta[["week_from_start:treatmentSRSF1"]])
stopifnot(length(base)==1L,length(delta)==1L,is.finite(base),is.finite(delta))
results <- data.frame(GFP_posterior_mean_slope=base,
                      SRSF1_posterior_mean_slope=base+delta,
                      relative_reduction_from_mean_slopes=-delta/base)
write.csv(results,file.path(directory,"posterior_slope_contrast.csv"),row.names=FALSE)
print(results)
