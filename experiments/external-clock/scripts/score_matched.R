suppressPackageStartupMessages({library(sva);library(h2o)})
args <- commandArgs(TRUE)
if(length(args)!=4) stop("usage: score_matched.R MODEL_DIR RAW_COUNTS_TSV SAMPLE_MANIFEST_TSV OUTPUT_DIR")
modeldir <- normalizePath(args[1]); datafile <- normalizePath(args[2]); manifest <- normalizePath(args[3])
dir.create(args[4],showWarnings=FALSE,recursive=TRUE); dest <- normalizePath(args[4])
setwd(modeldir)
samples <- read.delim(manifest,check.names=FALSE,stringsAsFactors=FALSE)
required <- c("sample_id","donor","block","arm","libprep")
stopifnot(all(required%in%names(samples)), !anyNA(samples[required]), all(as.matrix(samples[required])!=""),
 !anyDuplicated(samples$sample_id),all(samples$arm%in%c("candidate","reference")),all(samples$libprep%in%c("Total","mRNA")))
sets <- split(samples,interaction(samples$donor,samples$block,drop=TRUE))
stopifnot(all(vapply(sets,function(x) length(unique(x$arm))==2 && length(unique(x$libprep))==1,logical(1))))
dat <- read.delim(datafile,check.names=FALSE)
ids <- sub("\\..*$","",as.character(dat[[1]]))
stopifnot(!anyNA(ids),!anyDuplicated(ids),all(samples$sample_id%in%names(dat)))
gt <- readRDS("GenesForTPMNorm.rds");gl <- readRDS("GeneLengths.rds")[gt]
if(!all(gt%in%ids)) stop("Incomplete normalization genes: ",sum(!gt%in%ids)," absent. Review missingness and calibration before scoring.")
raw <- as.matrix(dat[match(gt,ids),samples$sample_id,drop=FALSE]);rownames(raw)<-gt
stopifnot(is.numeric(raw),all(is.finite(raw)),all(raw>=0),all(raw==floor(raw)),all(colSums(raw)>0))
ref <- new.env(); load("SVAModel.RData",envir=ref);tr <- ref$samples_new_train_train
rpk <- raw/as.numeric(gl); mat <- log1p(sweep(rpk,2,colSums(rpk),"/")*1e6)[rownames(tr),,drop=FALSE]
conn <- h2o.init(ip="127.0.0.1",port=55469,bind_to_localhost=TRUE,nthreads=4,max_mem_size="5G")
models <- Sys.glob("GLM_model_R*");stopifnot(length(models)==1)
model <- h2o.loadModel(normalizePath(models))
score <- function(logx,lib) {
 x <- fsva(as.matrix(tr),model.matrix(~Age+Gene+Dox,ref$meta_comb_train_train),ref$out,as.matrix(logx),"exact")$new
 frame <- data.frame(LibType=factor(as.character(lib), levels=c("mRNA","Total")),t(x),check.names=FALSE)
 inp <- as.h2o(frame);pred <- h2o.predict(model,inp); a <- as.data.frame(pred)[[1]]
 h2o.rm(c(h2o.getId(inp),h2o.getId(pred)))
 ifelse(a<=0, exp(a+log(21))-1,21*a+20)
}

samples$score <- score(mat,samples$libprep)
write.table(samples,file.path(dest,"samples.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
block <- aggregate(score~donor+block+arm,samples,mean)
b <- reshape(block,idvar=c("donor","block"),timevar="arm",direction="wide")
b$candidate_minus_reference <- b$score.candidate-b$score.reference
write.table(b,file.path(dest,"paired_blocks.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
donors <- aggregate(candidate_minus_reference~donor,b,mean)
write.table(donors,file.path(dest,"paired_donors.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
h2o.shutdown(prompt=FALSE)
