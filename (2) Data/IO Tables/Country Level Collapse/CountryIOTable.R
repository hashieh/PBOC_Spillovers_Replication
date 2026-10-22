rm(list = ls())

library(here)
library(R.matlab)

here::i_am("(2) Data/IO Tables/Country Level Collapse/CountryIOTable.R")

years <- 2009:2019
input_files <- here(
  "(2) Data", "IO Tables", "Tables",
  paste0(years, "MRIO_Aggregate_NoBRHKVN.csv")
)

to_raw_matrix <- function(file, year) {
  table <- read.csv(file)
  matrix <- as.matrix(table[, -1])
  storage.mode(matrix) <- "double"

  if (!identical(dim(matrix), c(77L, 77L))) {
    stop(year, " IO matrix must be 77 x 77 after removing its index column.")
  }

  matrix
}

collapse_to_country <- function(matrix) {
  # The raw matrix contains seven consecutive industries per country.
  # Sum supplier rows and customer columns within each country, preserving
  # the original supplier-row/customer-column orientation. MATLAB handles
  # the downstream transpose and direction-specific row normalization.
  country <- rep(seq_len(11), each = 7)
  source_destination <- rowsum(matrix, country, reorder = FALSE)
  source_destination <- t(rowsum(t(source_destination), country, reorder = FALSE))
  source_destination
}

annual_matrices <- Map(to_raw_matrix, input_files, years)

W2009 <- collapse_to_country(annual_matrices[[1]])
W2019 <- collapse_to_country(annual_matrices[[11]])
Wavg <- collapse_to_country(Reduce(`+`, annual_matrices) / length(annual_matrices))

output_dir <- here("(3) HetSAR", "Country Level")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

writeMat(file.path(output_dir, "2009MRIO.mat"), mat_var = W2009)
writeMat(file.path(output_dir, "2019MRIO.mat"), mat_var = W2019)
writeMat(file.path(output_dir, "AvgMRIO.mat"), mat_var = Wavg)
