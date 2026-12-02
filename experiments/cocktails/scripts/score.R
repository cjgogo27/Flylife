suppressPackageStartupMessages({
  library(sva)
  library(h2o)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
root <- normalizePath(args[1])
setwd(normalizePath(args[2]))
out <- file.path(root, "results")
inputs <- file.path(root, "inputs")
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
norm_ids <- readRDS("GenesForTPMNorm.rds")
lengths <- unname(readRDS("GeneLengths.rds")[norm_ids])
stopifnot(all(is.finite(lengths)), min(lengths) > 0)
ref <- new.env()
load("SVAModel.RData", envir=ref)
train <- as.matrix(ref$samples_new_train_train)
sva_ids <- rownames(train)
design <- model.matrix(~Age + Gene + Dox, ref$meta_comb_train_train)
lookup <- readRDS("EnsemblIdToSymbol_Sep2025.rds")[,1:2]
lookup <- unique(lookup[lookup[[1]] %in% norm_ids & !is.na(lookup[[2]]) & lookup[[2]] != "", ])
ambiguous <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
lookup <- lookup[!ambiguous(lookup[[1]]) & !ambiguous(lookup[[2]]), ]
normalize <- function(counts) {
  rpk <- counts / lengths
  log1p(sweep(rpk, 2, colSums(rpk), "/") * 1e6)
}
make_input <- function(source) {
  dat <- read.delim(file.path(inputs, paste0(source, ".tsv")), check.names=FALSE, quote="")
  ids <- if (source == "archs4") lookup[[1]][match(dat[[1]], lookup[[2]])] else sub("\\..*$", "", dat[[1]])
  raw_counts <- as.matrix(dat[, -1, drop = FALSE])
  stopifnot(ncol(raw_counts) == ifelse(source=="archs4",24L,7L), is.numeric(raw_counts),
            all(is.finite(raw_counts)), all(raw_counts >= 0), all(raw_counts == round(raw_counts)),
            !anyDuplicated(colnames(raw_counts)))
  keep <- !is.na(ids) & ids %in% norm_ids & !ambiguous(ids)
  mat <- matrix(0, length(norm_ids), ncol(raw_counts), dimnames=list(norm_ids, colnames(raw_counts)))
  mat[ids[keep], ] <- raw_counts[keep, , drop=FALSE]
  list(counts=mat, seen=setNames(norm_ids %in% ids[keep], norm_ids))
}

applied <- readRDS("Applied.rds")
original <- readRDS("AllSamples_raw.rds")
anchors <- unique(c(as.character(head(subset(applied, LIBPrep=="Total")$SampleID, 2)),
                    as.character(head(subset(applied, LIBPrep=="mRNA")$SampleID, 2)),
                    as.character(subset(applied, LIB=="LIB049469")$SampleID)))
stopifnot(length(anchors) >= 4, all(anchors %in% names(original)))
original_anchors <- as.matrix(original[match(norm_ids, original$Geneid), anchors, drop=FALSE])
rownames(original_anchors) <- norm_ids
rm(original)
invisible(gc())
anchor_meta <- applied[match(anchors, applied$SampleID), , drop=FALSE]
h2o.init(ip="127.0.0.1", port=55461, startH2O=TRUE, nthreads=4, max_mem_size="5G", bind_to_localhost=TRUE)
models <- Sys.glob("GLM_model_R*")
stopifnot(length(models) == 1)
model <- h2o.loadModel(normalizePath(models))
glm_ids <- setdiff(names(h2o.coef(model))[h2o.coef(model) != 0], c("Intercept", "LibType.Total", "LibType.mRNA"))
correct <- function(x) {
  fsva(train, design, ref$out, x[sva_ids,,drop=FALSE], "exact")$new
}
predict_scores <- function(corrected, libs) {
  frame <- data.frame(LibType=factor(as.character(libs), levels=c("mRNA","Total")), t(corrected), check.names=FALSE)
  inp <- as.h2o(frame)
  p <- h2o.predict(model, inp)
  x <- as.data.frame(p)[[1]]
  h2o.rm(c(h2o.getId(inp), h2o.getId(p)))
  ifelse(x <= 0, exp(x + log(21))-1, 21*x+20)
}
baseline <- predict_scores(correct(normalize(original_anchors)), anchor_meta$LIBPrep)
write_tsv(data.frame(sample=anchors, original=anchor_meta$Preds, rerun=baseline), "anchors.tsv")
stopifnot(max(abs(baseline-anchor_meta$Preds)) < 1e-4)
out_pred <- out_cov <- out_mask <- out_id <- list()
for (source in c("archs4","dee2")) {
  dat <- make_input(source)
  seen <- dat$seen
  absent <- !seen[sva_ids]
  out_id[[source]] <- data.frame(source=source, gene=sva_ids, listed=unname(seen[sva_ids]),
                                 active_glm=sva_ids %in% glm_ids)
  frac <- colSums((original_anchors / lengths)[seen,,drop=FALSE]) / colSums(original_anchors / lengths)
  out_cov[[source]] <- data.frame(source=source, samples=ncol(dat$counts), norm_mapped=sum(seen),
            norm_total=length(seen), sva_mapped=sum(!absent), sva_total=length(absent),
            glm_mapped=sum(glm_ids %in% names(seen)[seen]), glm_total=length(glm_ids), anchor_mass_min=min(frac))
  masked <- original_anchors
  masked[!seen,] <- 0
  x <- normalize(cbind(dat$counts, masked))[sva_ids,,drop=FALSE]
  for (mode in c("zero","training_mean")) {
    xm <- x
    if (mode == "training_mean" && any(absent)) xm[absent,] <- rowMeans(train)[absent]
    cx <- correct(xm)
    n <- ncol(dat$counts)
    for (lib in c("mRNA","Total")) {
      score <- predict_scores(cx, c(rep(lib, n), as.character(anchor_meta$LIBPrep)))
      key <- paste(source, mode, lib)
      out_pred[[key]] <- data.frame(source=source, impute=mode, library=lib,
                                    sample=colnames(dat$counts), score=head(score, n))
      if (lib == "mRNA") out_mask[[key]] <- data.frame(source=source,impute=mode,sample=anchors,
                                             original=baseline,masked=tail(score,length(anchors)))
    }
  }
}
write_tsv(do.call(rbind,out_pred), "scores.tsv")
write_tsv(do.call(rbind,out_cov), "coverage.tsv")
write_tsv(do.call(rbind,out_mask), "masked_anchors.tsv")
write_tsv(do.call(rbind,out_id), "feature_coverage.tsv")
capture.output(sessionInfo(), file=file.path(out,"R-session.txt"))
h2o.shutdown(prompt=FALSE)
