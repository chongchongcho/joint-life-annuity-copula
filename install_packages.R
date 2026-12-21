# Install the packages required by main.R without reinstalling available packages.
required_packages <- c(
  "copula", "ggplot2", "dplyr", "tidyr", "readr",
  "patchwork", "scales", "mvtnorm", "ragg"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
} else {
  message("All required R packages are already available.")
}
