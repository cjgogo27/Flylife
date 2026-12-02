expected <- c(sva='3.46.0', h2o='3.44.0.3', DESeq2='1.38.3', plotly='4.12.1',
              plyr='1.8.9', stringr='1.6.0', dplyr='1.2.1', readr='2.2.0',
              limma=NA, DescTools=NA, psych=NA)
installed <- vapply(names(expected), function(pkg) {
  if (requireNamespace(pkg, quietly=TRUE)) as.character(packageVersion(pkg)) else NA_character_
}, character(1))
profile <- data.frame(package=names(expected), expected=unname(expected), installed=unname(installed))
write.table(profile, "packages.tsv", sep="\t", row.names=FALSE, quote=FALSE)
print(profile)
print(sessionInfo())
if (anyNA(installed)) stop("Missing R packages. See packages.tsv.")
differs <- !is.na(expected) & expected != installed
if ((as.character(getRversion()) != "4.2.1" || any(differs)) &&
    Sys.getenv("ALLOW_CLOCK_VERSION_DIFFERENCES") != "1") {
  stop("Package versions differ; provide the authors' versions, or explicitly run a sensitivity analysis.")
}

