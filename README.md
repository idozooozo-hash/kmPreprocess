# kmPreprocess (experimental)

An experimental R package for preprocessing formatted ADMET data. Installation and results have not yet been independently validated. Do not use this version for production analysis until verified.

## Requirements

- R and R packages `openxlsx`, `dplyr`, and `reticulate`.
- Python with RDKit installed. Installing this R package does not install RDKit automatically.

## Install from GitHub

```r
install.packages("remotes")
remotes::install_github("idozooozo-hash/kmPreprocess")
```

## Usage

```r
library(kmPreprocess)
preprocess_admet(
  input_path = "C:/data/endpoint",
  output_dir = "C:/data/preprocessed",
  python_path = "C:/path/to/python.exe"
)
```

`input_path` may refer to a formatted `.xlsx` file, a folder of `.xlsx` files, or a compatible integrated `.Rdata` file. Excel inputs are assumed to have already been integrated and filtered according to the project template. Additional SMILES information available only in the Rdata file cannot be recovered from Excel files.

The tool creates Filtered and AI-ready folders and an excluded-records file. It prints progress messages to the R console. Molecular weights are calculated using RDKit. Estimated human intestinal permeability is reported separately from measured values.

## Status and limitations

The package and installation instructions have not been tested in an R/RDKit environment. Confirm preprocessing rules, units and output on representative data before use. The maintainer contact and licensing terms remain to be confirmed. No experimental data are included.
