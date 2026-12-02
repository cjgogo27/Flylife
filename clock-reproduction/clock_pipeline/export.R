stopifnot(identical(as.character(meta_comb_apply_wPreds$SampleID), rownames(inp_sva_test)),
          !anyDuplicated(meta_comb_apply_wPreds$SampleID), all(is.finite(meta_comb_apply_wPreds$Preds)))
load("TrainTestSamples.RData")
meta_comb_apply_wPreds$Set <- ifelse(meta_comb_apply_wPreds$SampleID %in% trainSamples, "Train",
             ifelse(meta_comb_apply_wPreds$SampleID %in% testSamples, "Test", "Application"))
eligible <- with(meta_comb_apply_wPreds, Set=="Train" |
                    (Set=="Test" & !(LIB %in% c("Fleischer","LIB049469"))))
options(digits=17)
write.table(meta_comb_apply_wPreds, "applied.tsv", sep="\t", row.names=FALSE, na="", qmethod="double")
validation <- meta_comb_apply_wPreds[eligible,c("SampleID","Line_age","Preds","LIB","Set")]
write.table(validation, "validation_predictions.tsv", sep="\t", row.names=FALSE, na="", qmethod="double")
h2o.shutdown(prompt=FALSE)

