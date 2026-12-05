required <- c("data.table", "dplyr", "tidyr", "ggplot2", "psych", "signal", "caTools", "patchwork")

options(repos = c(CRAN = "https://cloud.r-project.org/"))

for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
