#!/usr/bin/env Rscript
# Install the pinned comparison environment into the caller-selected R library.
# R_LIBS_USER must already exist. R uses its normal caches and repository configuration.
pins <- c(BiocManager = "1.30.28", jsonlite = "2.1.0", enrichit = "0.2.8", BiocVersion = "3.24.0",
          BiocParallel = "1.48.1", fgsea = "1.40.0", clusterProfiler = "4.22.1", DOSE = "4.8.0",
          topGO = "2.66.0", GO.db = "3.24.0")
stopifnot(getRversion() == "4.6.2")
library_path <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(library_path)) {
    stop("Create a separate directory and set R_LIBS_USER first")
}
options(repos = c(CRAN = "https://cran.r-project.org"), timeout = 300L)

installed_version <- function(package) {
    tryCatch(as.character(utils::packageVersion(package)), error = function(e) "")
}
need <- function(packages) {
    packages[vapply(packages, installed_version, character(1)) != pins[packages]]
}
cran_packages <- c("BiocManager", "jsonlite", "enrichit")
cran <- need(cran_packages)
if (length(cran)) {
    utils::install.packages(cran, lib = library_path, Ncpus = 2L)
}
bioc <- need(setdiff(names(pins), cran_packages))
if (length(bioc)) {
    BiocManager::install(bioc, lib = library_path, version = "3.24", ask = FALSE, update = FALSE,
                         force = TRUE, Ncpus = 2L)
}
incorrect <- need(names(pins))
if (length(incorrect)) {
    stop(paste("Pinned version missing or unavailable for", paste(incorrect, collapse = ", ")))
}
stopifnot(all(vapply(names(pins), requireNamespace, logical(1), quietly = TRUE)))
print(pins)
