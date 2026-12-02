# Export publication-aligned cohorts from an existing upstream run.
# Usage: Rscript --vanilla postprocess.R /path/to/work
where <- commandArgs(trailingOnly=TRUE)
stopifnot(length(where)==1L)
setwd(where)
all <- readRDS("Applied.rds")
counts_meta <- readRDS("AllSamples_meta.rds")
stopifnot(identical(as.character(all$SampleID), as.character(counts_meta$SampleID)),
          !anyDuplicated(all$SampleID), all(is.finite(all$Preds)))
load("TrainTestSamples.RData")
stopifnot(!anyDuplicated(trainSamples), !anyDuplicated(testSamples),
          length(intersect(trainSamples,testSamples))==0,
          all(c(trainSamples,testSamples) %in% all$SampleID))
all$Set <- ifelse(all$SampleID %in% trainSamples,"Train",ifelse(all$SampleID %in% testSamples,"Test","Application"))
eligible <- with(all,Set=="Train" | (Set=="Test" & !(LIB %in% c("Fleischer","LIB049469"))))
options(digits=17)
write.table(all, "applied.tsv", sep="\t", row.names=FALSE, na="", qmethod="double")
v <- all[eligible,c("SampleID","Line_age","Preds","LIB","Set")]
write.table(v, "validation_predictions.tsv", sep="\t", row.names=FALSE, na="", qmethod="double")
print(table(v$Set))

