# Prepare an isolated Python environment with RDKit for this R session.
setup_admet_environment = function() {
  if (reticulate::py_available(initialize = FALSE)) {
    if (!reticulate::py_module_available("rdkit")) {
      stop("Python is already initialized without RDKit. Restart R and run setup_admet_environment() before using Python.", call. = FALSE)
    }
    message("RDKit is already available in the current Python environment.")
    return(invisible(reticulate::py_config()))
  }
  old_python = Sys.getenv("RETICULATE_PYTHON", unset = NA_character_)
  ok = FALSE
  on.exit({
    if (!ok) {
      if (is.na(old_python)) Sys.unsetenv("RETICULATE_PYTHON") else Sys.setenv(RETICULATE_PYTHON = old_python)
    }
  }, add = TRUE)
  message("Setting up a managed Python environment with RDKit. First-time setup may require internet access and several minutes.")
  Sys.setenv(RETICULATE_PYTHON = "managed")
  tryCatch({
    reticulate::py_require("rdkit")
    reticulate::import("rdkit", delay_load = FALSE)
  }, error = function(e) {
    stop("Python/RDKit setup failed. Check your internet connection or use a Python environment with RDKit already installed. Details: ", conditionMessage(e), call. = FALSE)
  })
  ok = TRUE
  message("Python and RDKit are ready for this R session.")
  invisible(reticulate::py_config())
}
