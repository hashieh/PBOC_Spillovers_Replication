rm(list=ls())
library(dplyr)
library(here)
library(R.matlab)

here::i_am("(2) Data/IO Tables/IOTablePrep.R")

# ---- Read all 11 years (2009-2019) ----
W1  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2009MRIO_Aggregate_NoBRHKVN.csv"))
W2  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2010MRIO_Aggregate_NoBRHKVN.csv"))
W3  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2011MRIO_Aggregate_NoBRHKVN.csv"))
W4  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2012MRIO_Aggregate_NoBRHKVN.csv"))
W5  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2013MRIO_Aggregate_NoBRHKVN.csv"))
W6  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2014MRIO_Aggregate_NoBRHKVN.csv"))
W7  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2015MRIO_Aggregate_NoBRHKVN.csv"))
W8  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2016MRIO_Aggregate_NoBRHKVN.csv"))
W9  <- read.csv(here("(2) Data", "IO Tables", "Tables", "2017MRIO_Aggregate_NoBRHKVN.csv"))
W10 <- read.csv(here("(2) Data", "IO Tables", "Tables", "2018MRIO_Aggregate_NoBRHKVN.csv"))
W11 <- read.csv(here("(2) Data", "IO Tables", "Tables", "2019MRIO_Aggregate_NoBRHKVN.csv"))

# ---- Convert each annual table to a raw 77 x 77 numeric matrix ----
to_raw_matrix <- function(table, year) {
  if (!"X" %in% names(table)) {
    stop(year, " IO table is missing the CSV index column X.")
  }
  if (!identical(as.numeric(table$X), as.numeric(seq_len(77)))) {
    stop(year, " IO table does not have the expected 1:77 row ordering.")
  }

  matrix <- as.matrix(select(table, -X))
  storage.mode(matrix) <- "double"

  if (!identical(dim(matrix), c(77L, 77L))) {
    stop(year, " IO matrix must be 77 x 77 after removing X.")
  }
  if (any(!is.finite(matrix))) {
    stop(year, " IO matrix contains a missing or non-finite value.")
  }

  matrix
}

annual_tables <- list(W1, W2, W3, W4, W5, W6, W7, W8, W9, W10, W11)
years <- 2009:2019
annual_matrices <- Map(to_raw_matrix, annual_tables, years)

# Confirm that every annual matrix uses the same column ordering.
reference_columns <- colnames(annual_matrices[[1]])
same_column_order <- vapply(
  annual_matrices,
  function(matrix) identical(colnames(matrix), reference_columns),
  logical(1)
)
if (!all(same_column_order)) {
  stop("Column ordering is not identical across the 2009-2019 IO matrices.")
}

# Raw element-by-element average. Do not row-normalize or transpose in R;
# MATLAB performs the direction-specific transpose and row normalization.
W2009 <- annual_matrices[[1]]
W2019 <- annual_matrices[[11]]
WavgFull <- Reduce(`+`, annual_matrices) / length(annual_matrices)

if (all(abs(rowSums(W2009) - 1) < 1e-10) ||
    all(abs(rowSums(W2019) - 1) < 1e-10) ||
    all(abs(rowSums(WavgFull) - 1) < 1e-10)) {
  stop("An output IO matrix appears to be row-normalized; expected raw values.")
}

# Export into correct folders for replication 
main_dir <- here("(3) HetSAR", "Country Industry")

writeMat(
  file.path(main_dir, "A_IC_2009_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2009
)
writeMat(
  file.path(main_dir, "A_IC_2019_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2019
)
writeMat(
  file.path(main_dir, "A_IC_AVG_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = WavgFull
)

cat("Saved raw Country Industry IO inputs to:", main_dir, "\n")
cat("  A_IC_2009_UPSTREAM.mat: raw 2009 matrix\n")
cat("  A_IC_2019_UPSTREAM.mat: raw 2019 matrix\n")
cat("  A_IC_AVG_UPSTREAM.mat: raw 2009-2019 arithmetic average\n")

# ================= Robust-shock Country Industry specification =================

# The robust-shock run changes the monetary-policy shocks, not the IO
# network, so it uses the same raw matrices as the main specification.
robust_dir <- here("(3) HetSAR", "Country Industry (Robust Shock)")

writeMat(
  file.path(robust_dir, "A_IC_2009_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2009
)
writeMat(
  file.path(robust_dir, "A_IC_2019_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2019
)
writeMat(
  file.path(robust_dir, "A_IC_AVG_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = WavgFull
)

cat("Saved raw robust-shock Country Industry IO inputs to:", robust_dir, "\n")
cat("  A_IC_2009_UPSTREAM.mat: raw 2009 matrix\n")
cat("  A_IC_2019_UPSTREAM.mat: raw 2019 matrix\n")
cat("  A_IC_AVG_UPSTREAM.mat: raw 2009-2019 arithmetic average\n")

# ================= Truncated Country Industry specification =================

# The truncated regression sample ends in 2015. Export its two endpoint
# matrices and the raw element-by-element 2009-2015 average using the same
# variable name and file structure as the main Country Industry inputs.
W2015 <- annual_matrices[[7]]
WavgTrunc <- Reduce(`+`, annual_matrices[1:7]) / 7

if (all(abs(rowSums(W2015) - 1) < 1e-10) ||
    all(abs(rowSums(WavgTrunc) - 1) < 1e-10)) {
  stop("A truncated-sample IO output appears to be row-normalized; expected raw values.")
}

truncated_dir <- here("(3) HetSAR", "Country Industry (Truncated)")

writeMat(
  file.path(truncated_dir, "A_IC_2009_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2009
)
writeMat(
  file.path(truncated_dir, "A_IC_2015_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = W2015
)
writeMat(
  file.path(truncated_dir, "A_IC_AVG_UPSTREAM.mat"),
  MRIOAggregateNoBRHKVN = WavgTrunc
)

cat("Saved raw truncated Country Industry IO inputs to:", truncated_dir, "\n")
cat("  A_IC_2009_UPSTREAM.mat: raw 2009 matrix\n")
cat("  A_IC_2015_UPSTREAM.mat: raw 2015 matrix\n")
cat("  A_IC_AVG_UPSTREAM.mat: raw 2009-2015 arithmetic average\n")
