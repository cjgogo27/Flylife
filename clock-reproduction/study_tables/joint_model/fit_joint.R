# Independent reconstruction of Fig. 6d (study DOI 10.1038/s43587-026-01234-8).
# Run from joint_model; specify pilot or publication and a fresh output directory.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L || !args[[1]] %in% c("pilot","publication")) {
  stop("Usage: Rscript fit_joint.R pilot|publication OUTPUT_DIRECTORY")
}
mode <- args[[1]]
output <- args[[2]]
if (dir.exists(output) && length(list.files(output,all.files=TRUE,no..=TRUE)) > 0L) {
  stop("Output directory must be fresh or empty")
}
dir.create(output, recursive=TRUE, showWarnings=FALSE)
required <- c(nlme="3.1-164",survival="3.8-3",JMbayes2="0.5-7")
for (package in names(required)) {
  if (!requireNamespace(package,quietly=TRUE) ||
      packageVersion(package) != package_version(required[[package]])) {
    stop(paste("Required package:", package, required[[package]]))
  }
}
library(nlme)
library(survival)
library(JMbayes2)
long <- read.csv("frailty_long.csv")
subjects <- read.csv("frailty_subjects.csv")
stopifnot(nrow(long)==293L,nrow(subjects)==19L,all(subjects$event==1L),min(long$week)==86L,
          length(unique(long$mouse))==19L,!anyDuplicated(subjects$mouse),
          setequal(unique(long$mouse),subjects$mouse))
mouse_ids <- sort(subjects$mouse)
long$mouse <- factor(long$mouse,levels=mouse_ids)
subjects$mouse <- factor(subjects$mouse,levels=mouse_ids)
long <- long[order(long$mouse,long$week_from_start),]
subjects <- subjects[order(subjects$mouse),]
long$treatment <- factor(long$treatment,levels=c("GFP","SRSF1"))
subjects$treatment <- factor(subjects$treatment,levels=c("GFP","SRSF1"))
lookup <- match(long$mouse, subjects$mouse)
stopifnot(all(long$treatment==subjects$treatment[lookup]),
          all(long$week_from_start <= subjects$survival_weeks[lookup]))
long_fit <- lme(frailty ~ week_from_start * treatment,
                random=list(mouse=pdDiag(~week_from_start)), data=long, method="REML")
surv_fit <- coxph(Surv(survival_weeks,event) ~ treatment,data=subjects,x=TRUE,model=TRUE)
write.csv(data.frame(term=names(fixef(long_fit)),estimate=unname(fixef(long_fit))),
          file.path(output,"lme_initial_estimates.csv"),row.names=FALSE)
capture.output(sessionInfo(), file=file.path(output,"session.txt"))
saveRDS(list(longitudinal=long_fit,survival=surv_fit),file.path(output,"submodels.rds"))
publication <- mode == "publication"
settings <- list(n_iter=if (publication) 2000000L else 3500L,
                 n_burnin=if (publication) 100000L else 500L,
                 n_thin=if (publication) 10L else 1L,
                 n_chains=3L, seed=123L,cores=min(3L,parallelly::availableCores()))
capture.output(dput(settings),file=file.path(output,"settings.txt"))
message("Starting reconstructed JMbayes2 run (",mode,"); pilot values are diagnostic only")
fit <- jm(surv_fit, long_fit, time_var="week_from_start", data_Surv=subjects,id_var="mouse",
          functional_forms=~value(frailty),control=settings)
saveRDS(fit,file.path(output,"joint_fit.rds"))
capture.output(print(summary(fit)),file=file.path(output,"joint_summary.txt"))
message("Joint summary and posterior fit saved to ",output)
