suppressPackageStartupMessages({library(sva);library(h2o)})
root <- normalizePath(commandArgs(TRUE)[1]); setwd(Sys.getenv("CLOCK_MODEL_WORK", file.path(root, "..", "..", "clock-reproduction", "frozen-model")))
out <- file.path(root,"results"); inputs <- file.path(root,"inputs")
gt <- readRDS("GenesForTPMNorm.rds"); gl <- readRDS("GeneLengths.rds")[gt]
maps <- readRDS("EnsemblIdToSymbol_Sep2025.rds")[,1:2]
maps <- unique(maps[maps[[1]] %in% gt & !is.na(maps[[2]]) & maps[[2]]!="",])
maps <- maps[!(duplicated(maps[[1]])|duplicated(maps[[1]],fromLast=TRUE)|duplicated(maps[[2]])|duplicated(maps[[2]],fromLast=TRUE)),]
ref <- new.env();load("SVAModel.RData",envir=ref)
tr <- ref$samples_new_train_train; fg <- rownames(tr)
get_matrix <- function(filename,symbol,pattern) {
  p <- file.path(inputs,filename)
  dat <- if(symbol) read.csv(p,check.names=FALSE, fileEncoding="UTF-8-BOM") else read.delim(p,check.names=FALSE)
  ids <- if(symbol) maps[[1]][match(dat[[1]],maps[[2]])] else sub("\\..*","",dat[[1]])
  choice <- grep(pattern,colnames(dat),value=TRUE)
  all_absent <- rowSums(!is.na(dat[choice]))==0
  dat <- dat[!all_absent,,drop=FALSE]; ids <- ids[!all_absent]
  stopifnot(!anyNA(as.matrix(dat[choice])),all(as.matrix(dat[choice])>=0))
  mat <- matrix(0,length(gt),length(choice),dimnames=list(gt,choice))
  keep <- !is.na(ids)&ids%in%gt& !duplicated(ids)&!duplicated(ids,fromLast=TRUE)
  mat[ids[keep],] <- as.matrix(dat[keep,choice,drop=FALSE])
  list(x=mat,seen=gt%in%ids[keep],source=filename)
}
ds <- list(symbols=get_matrix("Rawcounts_InVitroaging_Treatments.csv",TRUE,"^(C|Met|Rap)_IBK[0-9]+_M[0-9]+$"),
           ensembl=get_matrix("Rawcounts_InVitroaging_Treatments1.txt",FALSE,"^M[0-9]+_(Ctrl|Metformin|Rapamycin)$"))
app <- readRDS("Applied.rds"); raw <- readRDS("AllSamples_raw.rds")
tech <- unique(c(as.character(head(subset(app,LIBPrep=="Total")$SampleID,2)),as.character(head(subset(app,LIBPrep=="mRNA")$SampleID,2)),as.character(subset(app,LIB=="LIB049469")$SampleID)))
stopifnot(length(tech)>=4,all(tech%in%names(raw)))
anc <- as.matrix(raw[match(gt,raw$Geneid),tech,drop=FALSE]);rownames(anc)<-gt; rm(raw);gc()
tpm <- function(x) {r <- x/as.numeric(gl);log1p(sweep(r,2,colSums(r),"/")*1e6)}
conn <- h2o.init(ip="127.0.0.1",port=55439,startH2O=TRUE,nthreads=4,max_mem_size="5G",bind_to_localhost=TRUE)
on.exit(try(h2o.shutdown(prompt=FALSE),silent=TRUE),add=TRUE)
model <- h2o.loadModel(normalizePath(Sys.glob("GLM_model_R*")[1]))
glm_feats <- setdiff(names(h2o.coef(model))[h2o.coef(model)!=0], c("Intercept","LibType.Total","LibType.mRNA"))
meta_anc <- app[match(tech,app$SampleID),]
score <- function(logx,lib) {
 x <- fsva(as.matrix(tr),model.matrix(~Age+Gene+Dox,ref$meta_comb_train_train),ref$out,as.matrix(logx),"exact")$new
 frame <- data.frame(LibType=factor(as.character(lib), levels=c("mRNA","Total")),t(x),check.names=FALSE)
 inp <- as.h2o(frame);pred <- h2o.predict(model,inp); a <- as.data.frame(pred)[[1]]
 h2o.rm(c(h2o.getId(inp),h2o.getId(pred)))
 ifelse(a<=0, exp(a+log(21))-1,21*a+20)
}
basepred <- score(tpm(anc)[fg,,drop=FALSE],meta_anc$LIBPrep)
err <- max(abs(basepred-meta_anc$Preds)); write.table(data.frame(tech,basepred,original=meta_anc$Preds), file.path(out,"anchors.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(!is.finite(err)||err>1e-4) stop("anchor failed: ",err)
reference_mean <- rowMeans(tr)
cover <- list();pred_all <- list();calib <- list()
for (key in names(ds)) {
 d <- ds[[key]]; names(d$seen)<-gt
 colnames(d$x) <- colnames(d$x)
 cover[[key]] <- data.frame(series=key,norm_mapped=sum(d$seen),norm_total=length(gt),sva_mapped=sum(d$seen[fg]),sva_total=length(fg),glm_mapped=sum(d$seen[intersect(gt,glm_feats)]),glm_total=length(glm_feats),anchor_norm_mass_min=min(colSums((anc/as.numeric(gl))[d$seen,,drop=FALSE])/colSums(anc/as.numeric(gl))))
 for (mode in c("unlisted_zero","unlisted_training_mean")) {
  masked <- anc;masked[!d$seen,] <- 0
  mat <- tpm(cbind(d$x,masked))[fg,,drop=FALSE]
  missing <- !d$seen[fg]
  if(mode=="unlisted_training_mean"&&any(missing)) mat[missing,] <- reference_mean[missing]
  val <- score(mat,c(rep("mRNA",ncol(d$x)),as.character(meta_anc$LIBPrep)))
  pred_all[[paste(key,mode)]] <- data.frame(series=key,mode=mode,sample=colnames(d$x),age_score=head(val,ncol(d$x)))
  calib[[paste(key,mode)]] <- data.frame(series=key,mode=mode,sample=tech,masked=tail(val,length(tech)),original=basepred)
 }
}
save_tsv <- function(l,f) write.table(do.call(rbind,l),file.path(out,f),sep="\t",quote=FALSE,row.names=FALSE)
save_tsv(cover,"coverage.tsv");save_tsv(pred_all,"external_scores.tsv");save_tsv(calib,"masked_anchors.tsv")
h2o.shutdown(prompt=FALSE)

