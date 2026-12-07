\name{preprocessing}
\alias{preprocessing}
\alias{preprocess_admet}
\title{Preprocess formatted ADMET data}
\usage{preprocess_admet(input_path, output_dir, python_path = NULL)
preprocessing(input_path, output_dir, python_path = NULL)}
\arguments{
\item{input_path}{Path to an xlsx file, a folder of xlsx files, or an integrated Rdata file.}
\item{output_dir}{Path to the output folder.}
\item{python_path}{Optional path to a Python interpreter with RDKit.}
}
\description{Runs endpoint-level SMILES processing, filtering and aggregation. Excel inputs must already follow the K-MELLODDY template and integration rules.}
\value{An invisible list containing filtered data, AI-ready data and excluded records.}
