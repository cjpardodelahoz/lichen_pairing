#!/usr/bin/env Rscript

# Install and verify the exact R/Bioconductor plotting stack used by tree figures.
# This script is invoked automatically by scripts/software/setup_environment.sh.

required_r <- package_version("4.2.0")
if (getRversion() < required_r || getRversion() >= package_version("4.3.0")) {
  stop("This plotting stack requires R >= 4.2.0 and < 4.3.0; got ", getRversion())
}

if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes", repos = "https://cloud.r-project.org")
}

install_url <- function(url, label) {
  cat("Installing", label, "from", url, "\n")
  remotes::install_url(url, dependencies = NA, upgrade = "never",
                       lib = .libPaths()[1])
}

install_url(
  "https://cran.r-project.org/src/contrib/Archive/ggplot2/ggplot2_3.4.0.tar.gz",
  "ggplot2 3.4.0"
)
install_url(
  "https://cran.r-project.org/src/contrib/Archive/ggnewscale/ggnewscale_0.4.8.tar.gz",
  "ggnewscale 0.4.8"
)
install_url(
  "https://cran.r-project.org/src/contrib/Archive/patchwork/patchwork_1.1.2.tar.gz",
  "patchwork 1.1.2"
)

cat("Installing tidytree 0.4.2 before treeio/ggtree\n")
remotes::install_url(
  "https://cran.r-project.org/src/contrib/Archive/tidytree/tidytree_0.4.2.tar.gz",
  upgrade = "never",
  force = TRUE,
  lib = .libPaths()[1]
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
cat("Installing treeio, ggtree, and ggtreeExtra from Bioconductor 3.16\n")
BiocManager::install(
  c("treeio", "ggtree", "ggtreeExtra"),
  version = "3.16",
  update = FALSE,
  ask = FALSE,
  force = TRUE,
  lib = .libPaths()[1]
)

expected <- c(
  ggplot2 = "3.4.0",
  ggnewscale = "0.4.8",
  patchwork = "1.1.2",
  treeio = "1.22.0",
  ggtree = "3.6.2",
  ggtreeExtra = "1.8.1"
)

cat("\nVerifying installed versions:\n")
for (pkg in names(expected)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package ", pkg, " is missing")
  }
  actual <- as.character(packageVersion(pkg))
  if (actual != expected[[pkg]]) {
    stop("", pkg, " is ", actual, " but ", expected[[pkg]], " is required")
  }
  cat("  ", pkg, "=", actual, "\n", sep = "")
}

cat("\nFig. S5 plotting stack installed and verified.\n")
