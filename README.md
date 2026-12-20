# Journey to the (North, South, East, and) West: Global Spillovers of Chinese Monetary Policy (Replication Package)

**Authors:** Harrison Shieh and Anirban Sanyal

**Replication-package version:** December 2026 for the European Economic Review

**Github Repo**: <https://github.com/hashieh/PBOC_Spillovers_Replication>

## Overview

This package reproduces the monetary-policy factors, data transformations, heterogeneous spatial autoregression (HetSAR) estimates, local projections, and figures used in the paper. The workflow uses R for data preparation and plotting and MATLAB for HetSAR estimation and local projections.

Run the replication in this order:

1. Estimate the Chinese monetary-policy shocks.
2. Construct the return panels and input-output weighting matrices.
3. Run the initial panel regression and HetSAR specifications, then produce the SAR figures.
4. Run the local projections, then produce the local-projection figures.

The replication package has numbered the folders in the root directory in the order in which to proceed.

The clean repository contains source inputs, code, helper routines, and documentation. Data required to run the analysis are either generated from the scripts or directly provided.

All paths are relative to the repository root. R scripts use `here::i_am()` to locate that root. No need to change any directories.

### Which program runs each file

- Files ending in `.R` are R scripts.
- Files ending in `.m` are MATLAB scripts or functions. Open and run the identified entry script in desktop MATLAB. There is no need to run any of the subroutines, the main `.m` file in each specification is sufficient.

## Data Availability and Provenance Statements

The package provides the processed or concorded inputs needed to execute the replication code. We do not provide the underlying licensed Interest Rate Swap data or raw sector-index returns from Bloomberg, as well as macrodata from CEIC. We provide the cleaned IO tables but not the raw ADB MRIO Tables.


### Dataset List

| Data or purpose | Package file(s) | Provenance and notes | Provided |
|---|---|---|---|
| Processed PBOC IRS surprises | `(2) Data/Monetary Policy Shocks/ProcessedIRSSurprise.csv` | Author-constructed processed surprises derived from licensed IRS data; raw IRS observations are excluded | Yes |
| Announcement and overlap inputs | `AnnouncmentDates_Updated2025.xlsx`, `BOJShocks.xlsx`, `Politburo Meeting Topics.xlsx`, `communique_classified.csv`, and `policy_keyword_mapping.pdf` in `(2) Data/Monetary Policy Shocks` | PBOC announcement dates, Bank of Japan shocks, and author-classified State Council/Politburo announcements | Yes |
| Country-industry equity returns | `(2) Data/Country Industry Returns/CountryIndustryReturns.dta` | Author-constructed monthly country-industry returns from Bloomberg sector indices; raw index levels are excluded | Yes |
| Country-level return input | `(2) Data/Country Returns/CountryIndustryReturns.dta` | Copy of the country-industry return input used by the country-level panel builder | Yes |
| ADB MRIO inputs | `(2) Data/IO Tables/Tables/2009MRIO_Aggregate_NoBRHKVN.csv` through `2019MRIO_Aggregate_NoBRHKVN.csv` | Concorded 77-by-77 annual raw-flow matrices derived from ADB MRIOT tables | Yes |
| Intermediate-goods trade | `(2) Data/Intermediate Goods Trade/WITS-Partner2018.xlsx` | World Integrated Trade Solution intermediate-goods trade data | Yes |
| Industrial-production LP input | `(4) Local Projections/Industrial Production LP/RealSide.xlsx` | Constructed monthly analysis dataset; industrial production is sourced from CEIC | Yes |
| Producer-price LP input | `(4) Local Projections/PPI LPs/Consolidated.csv` | Constructed monthly analysis dataset used for Japan, South Korea, and Germany from FRED | Yes |
| VIX and global-factor LP inputs | `monthly_vix_global_pboc.csv` and `vix_daily_persistence.csv` in `(4) Local Projections/VIX and Global Factor LPs` | Factors from Miranda-Agrippino and Rey (2020), “U.S. Monetary Policy and the Global Financial Cycle,” *The Review of Economic Studies*, 87(6), 2754–2776, https://doi.org/10.1093/restud/rdaa019, VIX from FRED. Constructed analysis datasets used by the supplied MATLAB programs | Yes |

## Computational Requirements

### Software Requirements

#### R

The scripts require R and the following packages:

`circlize`, `dplyr`, `ggplot2`, `ggthemes`, `haven`, `here`, `latex2exp`, `lubridate`, `openxlsx`, `plm`, `purrr`, `R.matlab`, `RColorBrewer`, `readxl`, `rlang`, `robustHD`, `stargazer`, `stringr`, `tibble`, `tidyr`, and `zoo`.

#### MATLAB

The validated environment is MATLAB R2026a Update 2 on Apple silicon. The HetSAR routines require:

- MATLAB
- Optimization Toolbox
- Statistics and Machine Learning Toolbox

The local-projection scripts use bundled helper routines and standard MATLAB functionality; also requires the Statistics and Machine Learning Toolbox.

### Controlled Randomness

HetSAR point estimation uses a reproducible multistart procedure. MATLAB's `twister` generator is initialized with seed `1234`. The candidate set consists of the estimator's default initial value and 10 seeded pseudorandom initial values. For each random start, the initial rho values are Gaussian draws scaled by `0.10` and clipped to `[-0.90, 0.90]`, the beta values are Gaussian draws scaled by `0.10`, and the variance values are exponentiated Gaussian draws scaled by `0.10`. Each candidate is optimized separately with `fmincon`, and the solution with the lowest negative-log-likelihood objective is retained.

The observation-level Mammen wild bootstrap sets MATLAB's random-number seed to the bootstrap replication counter (`rng(b)`). The monetary-policy factor diagnostics use R seed `10`, while the Table 4 bootstrap uses R seed `123`. Holding the inputs, bootstrap count, MATLAB release, toolbox versions, and R environment fixed therefore reproduces the same point estimates and bootstrap draws on the same software stack. Very small floating-point differences may remain across operating systems or software releases.

## Description of Programs and Code

| Directory | Purpose |
|---|---|
| `(1) Chinese MP Shocks` | Estimates main and purged Target/Path factors and constructs the announcement-overlap table |
| `(2) Data/IO Tables` | Builds the country-industry and country-level MATLAB weighting-matrix inputs |
| `(2) Data/Country Industry Returns` | Winsorizes returns, merges shocks, standardizes shocks, residualizes returns, and builds the three country-industry estimation panels |
| `(2) Data/Country Returns` | Constructs the country-level balanced panel |
| `(3) HetSAR/Table 4 Initial` | Runs the baseline panel regression and exports Table 4 results |
| `(3) HetSAR/Country Industry` | Runs the main country-industry HetSAR specification and produces SAR figures |
| `(3) HetSAR/Country Industry (Robust Shock)` | Runs the purged-shock robustness specification |
| `(3) HetSAR/Country Industry (Truncated)` | Runs the 2009–2015 stability sample |
| `(3) HetSAR/Country Level` | Runs the 11-country aggregation |
| `(4) Local Projections` | Runs the industrial-production, VIX/global-factor, and producer-price local projections and plots |
| `Figure Construction` | Produces the non-model reference figures and stores the frozen chord-diagram assets |
| `Figures` | Receives generated figures; `figure_manifest.csv` maps their generated filenames to manuscript figure numbers and producing scripts or source assets |

The plotting scripts retain their original generated filenames. In `Figures/figure_manifest.csv`, `figure_file` identifies the generated filename, while `manuscript_figure` identifies the figure number in the paper or its supplemental appendix. Figures 1a–17 retain their original numbering. Generated files `Figure_18.png`–`Figure_23.png` correspond to Appendix A Figures A.1–A.6; generated files `Figure_24.png`–`Figure_31.png` correspond to Supplemental Appendix B Figures B.1–B.8. The corresponding manuscript artwork files are named `Figure_A1.png`–`Figure_A6.png` and `Figure_B1.png`–`Figure_B8.png`, respectively. Use this mapping when comparing the replication outputs with the paper; the replication scripts do not need to be renamed or edited.

The direction/year-specific HetSAR CSV files are the canonical estimation results. The single MAT result file in each HetSAR `output` directory is overwritten by later runs, while the CSV filenames preserve the network direction, IO year, and decomposition.

The HetSAR runs export the numerical result columns needed for the manuscript tables. They do not assemble or format complete manuscript tables.

No master script currently automates all 24 interactive HetSAR runs. Run the stages below in the stated order.

## Instructions

### Stage 1: Estimate the Monetary-Policy Shocks

From the repository root, run:

```sh
Rscript "(1) Chinese MP Shocks/main_factorestimation.R"
Rscript "(1) Chinese MP Shocks/announcement_overlap_table.R"
Rscript "(1) Chinese MP Shocks/FactorEstimation_PurgedAnnouncements.R"
```

`main_factorestimation.R` estimates the Target and Path factors and writes `(1) Chinese MP Shocks/PBOC_Factors.xlsx`. The workbook contains daily and monthly factors, PCA explained variation and loadings, Cragg-Donald results, and diagnostic regressions. It also writes Figures 2a and 2b.

`announcement_overlap_table.R` writes `(1) Chinese MP Shocks/AnnouncementOverlapTable.csv`.

`FactorEstimation_PurgedAnnouncements.R` excludes overlapping State Council and Bank of Japan announcements and writes:

- `(2) Data/Monetary Policy Shocks/ProcessedIRSSurprise_NOSCBOJ.csv`
- `(1) Chinese MP Shocks/PBOC_Factors_NOSCBOJ.xlsx`

### Stage 2: Construct the SAR Inputs

Run these R scripts in order:

```sh
Rscript "(2) Data/IO Tables/IOTablePrep.R"
Rscript "(2) Data/IO Tables/Country Level Collapse/CountryIOTable.R"
Rscript "(2) Data/Country Industry Returns/build_country_industry_panels.R"
Rscript "(2) Data/Country Returns/BalancePanelCountryLevel.R"
```

`IOTablePrep.R` reads the annual raw 77-by-77 IO tables. It does not transpose or row-normalize them. It writes the 2009, terminal-year, and raw arithmetic-average MAT files needed by the main, robust-shock, and truncated country-industry specifications. MATLAB later performs the direction-specific transpose and row normalization.

`CountryIOTable.R` collapses the same matrices to 11-by-11 country matrices and writes the country-level 2009, 2019, and average MAT files.

`build_country_industry_panels.R`:

- Removes Brazil, Hong Kong, and Vietnam.
- Winsorizes returns at the 1st and 99th percentiles before panel construction.
- Merges the main and purged monetary-policy factors.
- Standardizes Target and Path within each estimation sample.
- Annualizes returns once as `12 * 100`.
- Residualizes returns after the sample-specific merge and transformations.

It writes the Table 4 input, the three country-industry balanced panels, and `Figure_18.png` and `Figure_19.png` (Appendix A Figures A.1 and A.2). `BalancePanelCountryLevel.R` writes `(3) HetSAR/Country Level/CountryBalancePanel.csv`.

For Figures 1a and 1b, run:

```sh
Rscript "Figure Construction/IntermediateGoodsVisualization.R"
```

Figures 3 and 4 are the frozen chord diagrams in `Figure Construction/Source Assets`. `CircularNetworkPlot.R` creates reconstructions in `Figures/Diagnostics`, not the final manuscript versions. 

### Stage 3: Run the Initial Regression and HetSAR Specifications

After Stage 2, run:

```sh
Rscript "(3) HetSAR/Table 4 Initial/PanelRegression_Table4.R"
```

This writes `(3) HetSAR/Table 4 Initial/Table4_BaselineRegressionResults.csv` and reports bootstrap progress in the R console.

Next, open desktop MATLAB and run each entry script:

| Specification | MATLAB entry script | IO choices |
|---|---|---|
| Main country-industry | `(3) HetSAR/Country Industry/mainresults.m` | 2009, Average, 2019 |
| Robust shocks | `(3) HetSAR/Country Industry (Robust Shock)/robusthetsar.m` | 2009, Average, 2019 |
| Truncated sample | `(3) HetSAR/Country Industry (Truncated)/truncatedhetsar.m` | 2009, Average, 2015 |
| Country level | `(3) HetSAR/Country Level/countrylevelhetsar.m` | 2009, Average, 2019 |

For each specification, run every IO choice twice: once Upstream and once Downstream. This produces six runs per specification and 24 HetSAR runs in total. Enter 1,000 bootstrap repetitions and select `6` as the highest order of effects to reproduce the manuscript results. The resulting higher-order files contain orders `k = 0, ..., 6`.

Every HetSAR run:

- Estimates Target and Path jointly.
- Exports both LeSage-Pace and AAK decompositions.
- Uses the observation-level Mammen wild bootstrap for inference.
- Records every multistart candidate and the selected minimum objective in an optimization-diagnostics CSV.

After all six main country-industry runs are complete, run:

```sh
Rscript "(3) HetSAR/Country Industry/PlottingEffects_MASTER.R"
```

This reads the 2019 upstream and downstream main-result CSVs and writes `Figure_06.png`–`Figure_13.png` (Figures 6–13), `Figure_20.png`–`Figure_21.png` (Appendix A Figures A.3–A.4), and `Figure_24.png`–`Figure_31.png` (Supplemental Appendix B Figures B.1–B.8). The robustness and country-level specifications produce result files but no separate manuscript figures.

### Stage 4: Run the Local Projections and Plots

Each block follows the same sequence: first run the MATLAB estimator, then run its R plotting script. MATLAB writes IRF CSV files beside the input data; R writes figures with 90-percent confidence bands to `Figures`. Local projections will use the shocks generated in Stage 1 and 2, which do not need to be re-run. 

#### Industrial Production

Run `(4) Local Projections/Industrial Production LP/IndustrialProduction.m`, followed by:

```sh
Rscript "(4) Local Projections/Industrial Production LP/PlotIndustrialProduction.R"
```

Output: Figure 5.

#### VIX and Global Factor

Run these MATLAB files:

1. `(4) Local Projections/VIX and Global Factor LPs/VIXLP_Persistence.m`
2. `(4) Local Projections/VIX and Global Factor LPs/VIXLP_Monthly.m`
3. `(4) Local Projections/VIX and Global Factor LPs/GlobalFactorLP_Monthly.m`

Then run:

```sh
Rscript "(4) Local Projections/VIX and Global Factor LPs/LP_Analysis_VIX_Persistence.R"
Rscript "(4) Local Projections/VIX and Global Factor LPs/LP_Analysis_Monthly_GlobalFactor.R"
Rscript "(4) Local Projections/VIX and Global Factor LPs/LP_Analysis_Monthly_VIX_Global.R"
```

Outputs: Figures 14 and 15, plus `Figure_22.png` (Appendix A Figure A.5).

#### Producer Prices

Run `(4) Local Projections/PPI LPs/PPI.m`, followed by:

```sh
Rscript "(4) Local Projections/PPI LPs/PlotPPI.R"
```

The MATLAB script estimates Japan, South Korea, and Germany. Outputs: Figures 16 and 17, plus `Figure_23.png` (Appendix A Figure A.6).

## Expected Outputs and Validation Checks

After a complete run, verify that:

- `(1) Chinese MP Shocks` contains `PBOC_Factors.xlsx`, `PBOC_Factors_NOSCBOJ.xlsx`, and `AnnouncementOverlapTable.csv`.
- The required MAT files and balanced panels exist in the four HetSAR specification directories.
- Each HetSAR `output` directory contains six direction/year sets of `AvgRho`, `AvgBeta`, `AvgNetworkEffects`, and optimization-diagnostics CSVs.
- The main country-industry output contains the 2019 unit-level Rho, AAK/LeSage direct and indirect, and higher-order impact-estimate CSVs used by the plotter.
- Verify the generated files using the `figure_file` column in `Figures/figure_manifest.csv` and compare them with the corresponding `manuscript_figure`. For Figures 3 and 4, verify the frozen source assets listed in the `producer` column.
- The local-projection IRF CSVs and corresponding PNGs have timestamps later than the MATLAB and R scripts that produced them.

### Country-Industry Ordering in Raw HetSAR Results

The country-industry panels use the following country order:

1. Australia
2. Canada
3. Germany
4. India
5. Japan
6. South Korea
7. China
8. Taiwan
9. Thailand
10. United Kingdom
11. United States

Within each country, industries are ordered as Materials, Industrials, Consumer Discretionary, Consumer Staples, Healthcare, Financials, and Information Technology/Communications. The one-based unit index is `7 * (country position - 1) + industry position`.

These positions identify rows in the unit-level `Rho`, `Beta`, `Direct`, and `Indirect` CSV files and columns in the `Impact_Estimate_Target` and `Impact_Estimate_Path` files. Impact-estimate rows begin at network order zero. In two-column `Beta`, `Direct`, and `Indirect` exports, columns are Target then Path.

The country-level specification has 11 units in the same country order and no industry dimension. If inputs or sample definitions change, verify the retained units before applying this mapping.

## Known Manual Steps and Release Notes

- The 24 HetSAR runs require interactive selection of the IO year, network direction, bootstrap count, and highest order of effects. Use 1,000 bootstrap repetitions and a highest order of `6` for the manuscript results.
- Canonical HetSAR CSV outputs are produced automatically, but final manuscript table assembly is not yet automated.

## References and Additional Documentation

- The manuscript contains the complete citations for ADB MRIOT, Bloomberg, CEIC, WITS, the monetary-policy factors, and the econometric methods.
- `Figures/figure_manifest.csv` maps generated figure filenames to manuscript figure numbers, producing scripts, and source assets.
