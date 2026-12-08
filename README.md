# kmPreprocess (experimental)

An experimental R package for preprocessing formatted ADMET data. Installation and results have not yet been independently validated. Verify results before research use.

## Requirements

- R packages `openxlsx`, `dplyr`, and `reticulate` (version 1.41 or later).
- Python with RDKit. A managed environment can be prepared after installation.

## Installation

The repository is public. Install the development version without GitHub credentials using the installer below. Review [install.R](install.R) before running it; it downloads R dependencies and the package source.

```r
source("https://raw.githubusercontent.com/idozooozo-hash/kmPreprocess/main/install.R")
```

Alternatively, download the public source archive and install it locally in R:

```r
install.packages(c("openxlsx", "dplyr", "reticulate"))

archive = tempfile(fileext = ".tar.gz")
download.file(
  "https://github.com/idozooozo-hash/kmPreprocess/archive/refs/heads/main.tar.gz",
  destfile = archive,
  mode = "wb"
)
install.packages(archive, repos = NULL, type = "source")
```

Alternatively, if your GitHub credentials work:

```r
install.packages("remotes")
remotes::install_github("idozooozo-hash/kmPreprocess", upgrade = "never")
```

### HTTP 401: Bad credentials

An invalid or expired GitHub credential may cause `install_github()` to fail even for this public repository. Use the source archive installation above; it does not require deleting your stored credentials. Depending on the version of `remotes`, `auth_token = NULL` alone may still lead to credentials being looked up.

## Setup and usage

Restart R before selecting a Python environment.

```r
library(kmPreprocess)
# Optional: prepare managed Python and RDKit in this R session.
setup_admet_environment()

process_admet(
  input_path = "C:/data/endpoint",
  output_dir = "C:/data/preprocessed"
)
```

Alternatively, skip `setup_admet_environment()` and provide `python_path` to `process_admet()` for an existing Python environment with RDKit installed. The setup function prepares an isolated managed environment and may require internet access; it does not install Python dependencies during R package installation.

Input may be an xlsx file, a folder of xlsx files, or compatible integrated Rdata. Excel files must already satisfy the project template and integration rules. SMILES information retained only in Rdata cannot be recovered from Excel files. The function creates Filtered and AI-ready folders and an excluded-records file.

## Status and limitations

Installation and outputs have not been independently validated. Confirm rules, units and outputs with representative data. Maintainer details and licensing terms remain to be confirmed. No experimental data are included.
