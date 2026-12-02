# Serialize only the numeric JMbayes2 chain blocks and their public parameter labels.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript export_draws.R joint_fit.rds posterior_draws.rds")
fit <- readRDS(args[[1]])
raw <- fit$mcmc
stopifnot(length(raw) == 13L, all(vapply(raw, length, integer(1)) == 3L))
numeric_block <- function(x) {
    stopifnot(is.numeric(x), !is.null(dim(x)))
    labels <- dimnames(x)
    if (length(labels) && any(grepl("[/@\\\\]|:[/\\\\]", unlist(labels)))) {
        stop("Unexpected path-like or identifying string in parameter labels")
    }
    y <- array(as.numeric(x), dim(x), dimnames = labels)
    if (!is.null(attr(x, "mcpar"))) attr(y, "mcpar") <- as.numeric(attr(x, "mcpar"))
    stopifnot(identical(as.numeric(y), as.numeric(x)), identical(dim(y), dim(x)))
    y
}
blocks <- lapply(raw, function(chains) lapply(chains, numeric_block))
saveRDS(blocks, args[[2]], compress = "gzip", version = 3)
check <- readRDS(args[[2]])
stopifnot(identical(blocks, check))
slope <- Reduce("+", lapply(check$betas1, colMeans)) / length(check$betas1)
stopifnot(max(abs(slope - fit$statistics$Mean$betas1)) < 1e-10)
cat("Verified 13 blocks with 3 chains each; GFP and SRSF1 weekly slopes:",
    slope[["week_from_start"]], slope[["week_from_start"]] + slope[["week_from_start:treatmentSRSF1"]], "\n")

