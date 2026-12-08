# Install the public development version without using GitHub credentials.
# Run in an R console: source("https://raw.githubusercontent.com/idozooozo-hash/kmPreprocess/main/install.R")
required = c("openxlsx", "dplyr", "reticulate")
missing_packages = required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
if (utils::packageVersion("reticulate") < "1.41.0") {
  install.packages("reticulate", repos = "https://cloud.r-project.org")
}
archive = tempfile(fileext = ".tar.gz")
download.file(
  "https://github.com/idozooozo-hash/kmPreprocess/archive/refs/heads/main.tar.gz",
  destfile = archive,
  mode = "wb",
  quiet = FALSE
)
install.packages(archive, repos = NULL, type = "source")
message("If installation completed successfully, restart R before loading kmPreprocess.")
