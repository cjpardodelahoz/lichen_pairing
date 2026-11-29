#!/usr/bin/env Rscript

##### INSTALL THE PINNED GJAM PACKAGE #####

if (!requireNamespace("remotes", quietly = TRUE)) {
  stop("Install r-remotes from environment.yml before running this script.")
}

required_gjam_version <- package_version("2.7")

if (!requireNamespace("gjam", quietly = TRUE) ||
    utils::packageVersion("gjam") != required_gjam_version) {
  remotes::install_version(
    "gjam",
    version = "2.7",
    repos = "https://cloud.r-project.org",
    upgrade = "never",
    dependencies = NA
  )
}

cat("GJAM", as.character(utils::packageVersion("gjam")), "is installed.\n")
