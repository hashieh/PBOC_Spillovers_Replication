# WORK IN PROGRESS

# Preliminary Replication Instructions

## PBOC International Transmission

**Authors:** Anirban Sanyal and Harrison Shieh | **Version:** October 2026

## 1. Scope and required order

Run the replication in this order:

1. Estimate the monetary-policy (MP) shocks.
2. Clean the return data and construct the SAR weight matrices and balanced panels.
3. Run the SAR specifications and produce the SAR figures.
4. Run the local projections and produce the local-projection figures.

### Which program runs each file

- Files ending in `.R` are R scripts. Run them in R or RStudio by opening the file and running or sourcing the entire script. As a command-line alternative, run the displayed `Rscript "directory/file.R"` command from a Terminal opened at the replication-package root. `Rscript` is an R command and is never entered in MATLAB.
- Files ending in `.m` are MATLAB scripts or functions. Open and run the identified entry script in MATLAB. Do not run `.m` files through R or the `Rscript` command.

The command blocks beginning with `Rscript` therefore show an optional Terminal method for launching the R files; they do not represent MATLAB commands.

All paths are relative to the top-level `Replication Package` directory. The R scripts use `here::i_am()` to locate that directory, so run the scripts themselves rather than copying their contents into an interactive console. Existing generated files are included as reference outputs and will be overwritten when the corresponding script is rerun.

## 2. Software requirements

### R

The current scripts require:

`circlize`, `dplyr`, `ggplot2`, `ggthemes`, `haven`, `here`, `latex2exp`, `lubridate`, `openxlsx`, `plm`, `purrr`, `R.matlab`, `RColorBrewer`, `readxl`, `rlang`, `robustHD`, `stargazer`, `stringr`, `tidyr`, and `zoo`.

The package does not yet include an `renv` lockfile, so exact R and package versions are not pinned. Before public release, record `sessionInfo()` after a successful clean run.

### MATLAB

The validated environment is MATLAB R2026a Update 2 on Apple silicon. The HetSAR routines require:

- Optimization Toolbox.
- Statistics and Machine Learning Toolbox.

The local-projection scripts use bundled helper routines and standard MATLAB functionality. No third-party MATLAB packages are required. See `HetSAR/MATLAB_REQUIREMENTS.md` for the recorded system and reproducibility details.

## 3. Stage 1: estimate the MP shocks

Run from the package root:

```sh
Rscript "Chinese MP Shocks/main_factorestimation.R"
Rscript "Chinese MP Shocks/announcement_overlap_table.R"
Rscript "Chinese MP Shocks/FactorEstimation_PurgedAnnouncements.R"
```

### Main factor estimation

`Chinese MP Shocks/main_factorestimation.R` reads `Data/Monetary Policy Shocks/ProcessedIRSSurprise.csv`. It estimates the Target and Path factors and writes `Chinese MP Shocks/PBOC_Factors.xlsx`.

The workbook contains:

- Daily and monthly factors.
- PCA explained variation and loadings.
- Cragg-Donald results.
- Diagnostic regressions.

The script also writes Figures 2a and 2b to `Figures`.

### Announcement overlap table

`Chinese MP Shocks/announcement_overlap_table.R` combines the processed PBOC surprises with the State Council/Politburo classifications and BOJ shocks. It writes `Chinese MP Shocks/AnnouncementOverlapTable.csv`.

The package supplies the already classified State Council and Politburo inputs used in this step. The underlying HTML source files and the code used to parse and classify them are not included in the package and are available from the authors upon request.

### Purged-shock robustness factors

`Chinese MP Shocks/FactorEstimation_PurgedAnnouncements.R` removes overlapping State Council/Politburo and BOJ announcements. It writes:

- `Data/Monetary Policy Shocks/ProcessedIRSSurprise_NOSCBOJ.csv`
- `Chinese MP Shocks/PBOC_Factors_NOSCBOJ.xlsx`

These factors are used by the robust-shock SAR panel in Stage 2.

The raw licensed IRS series are not distributed. The replication begins from the processed IRS surprise file supplied in `Data/Monetary Policy Shocks`.

## 4. Stage 2: clean data and construct SAR inputs

Run the data builders in this order:

```sh
Rscript "Data/IO Tables/IOTablePrep.R"
Rscript "Data/IO Tables/Country Level Collapse/CountryIOTable.R"
Rscript "Data/Country Industry Returns/build_country_industry_panels.R"
Rscript "Data/Country Returns/BalancePanelCountryLevel.R"
```

### Weight matrices

`Data/IO Tables/IOTablePrep.R` reads the 2009-2019 raw 77-by-77 IO tables in `Data/IO Tables/Tables`. It does not transpose or row-normalize them. It writes the 2009, terminal-year, and raw arithmetic-average MATLAB files needed by the main, robust-shock, and truncated country-industry specifications.

MATLAB performs the direction-specific transpose and row normalization later.

`Data/IO Tables/Country Level Collapse/CountryIOTable.R` collapses the same 77-by-77 matrices to 11-by-11 country matrices and writes the 2009, 2019, and average MATLAB files to `HetSAR/Country Level`.

### Balanced return panels

`Data/Country Industry Returns/build_country_industry_panels.R`:

- Removes Brazil, Hong Kong, and Vietnam.
- Winsorizes returns at the 1st and 99th percentiles before panel construction.
- Merges the main and purged MP factors generated in Stage 1.
- Standardizes Target and Path within each estimation sample.
- Annualizes returns once as `12 * 100`.
- Residualizes returns after the sample-specific merge and transformations.

It writes:

- `HetSAR/Table 4 Initial/CountryIndustryReturns_Full_Win99.csv`
- The three country-industry balanced panels in their respective HetSAR folders.
- Figures 18 and 19.

`Data/Country Returns/BalancePanelCountryLevel.R` constructs the country-level balanced panel using the main factors and writes `HetSAR/Country Level/CountryBalancePanel.csv`.

For Figures 1a and 1b, run:

```sh
Rscript "Figure Construction/IntermediateGoodsVisualization.R"
```

Manuscript Figures 3 and 4 are the frozen chord diagrams in `Figure Construction/Source Assets`. `Figure Construction/CircularNetworkPlot.R` produces diagnostic reconstructions in `Figures/Diagnostics`; it is not the source of the final manuscript versions.

## 5. Stage 3: run the SAR specifications and plots

### Initial panel regression

After the Stage 2 return file exists, run:

```sh
Rscript "HetSAR/Table 4 Initial/PanelRegression_Table4.R"
```

This writes `HetSAR/Table 4 Initial/Table4_BaselineRegressionResults.csv`. The script reports bootstrap progress in the R console.

### HetSAR estimation

Open desktop MATLAB and run each entry script below. Each script locates its own inputs and subroutines and writes to an `output` folder beside the entry script.

| Specification | MATLAB entry script | IO choices |
|---|---|---|
| Main country-industry | `HetSAR/Country Industry/mainresults.m` | 2009, Average, 2019 |
| Robust shocks | `HetSAR/Country Industry (Robust Shock)/robusthetsar.m` | 2009, Average, 2019 |
| Truncated sample | `HetSAR/Country Industry (Truncated)/truncatedhetsar.m` | 2009, Average, 2015 |
| Country level | `HetSAR/Country Level/countrylevelhetsar.m` | 2009, Average, 2019 |

For each specification, run every IO choice twice: once as Upstream and once as Downstream. This is six runs per specification and 24 HetSAR runs in total. At each run, accept or enter the desired bootstrap count. The manuscript setting is 1,000 repetitions.

Every run:

- Estimates both Target and Path shocks.
- Exports the LeSage-Pace and AAK decompositions.
- Uses the original observation-level Mammen wild bootstrap for inference.

#### Convergence and random-number settings

Point estimation uses a reproducible multistart procedure to reduce sensitivity to the optimizer's initial values. MATLAB's `twister` random-number generator is initialized with seed `1234`. The routine evaluates 11 starting values: the estimator's default start plus 10 seeded pseudorandom starts. The default sets every spatial autoregressive coefficient and regression coefficient to zero and every unit-specific error variance to one. For each additional start, the spatial coefficients and regression coefficients are normal draws scaled by `0.10`; starting spatial coefficients are clipped to `[-0.90, 0.90]`; and starting variances are `exp(0.10 * normal draw)`, which keeps them positive.

This is a fixed, reproducible set of starting values rather than an evenly spaced Cartesian grid. Each candidate is optimized separately with `fmincon`, and the code retains the solution with the lowest negative-log-likelihood objective. This selection rule improves convergence reliability without changing the likelihood function or the underlying estimator. The optimization-diagnostics CSV records every candidate, its objective value, convergence statistics, the selected start, and seed `1234`.

The multistart routine restores MATLAB's prior random-number state before inference begins. The observation-level Mammen wild bootstrap then sets its seed separately to the bootstrap replication counter. Consequently, a fixed bootstrap count reproduces the same bootstrap draws on the same software stack.

The direction/year-specific CSV files are the canonical HetSAR results. The single MAT result file in each `output` folder is overwritten by later runs, whereas the CSV filenames preserve direction, IO year, and decomposition.

### Country–industry ordering in raw results

R constructs the country-industry panels in `CountryID`, `GICS`, and chronological date order. Each unit occupies a contiguous block of monthly observations. MATLAB imports and reshapes these blocks without sorting them again. The main, purged-shock, and truncated-sample panels currently share the following 77-unit order.

Countries appear in this order:

| Country position | Panel country value | Country |
|---|---|---|
| 1 | Australia | Australia |
| 2 | Canada | Canada |
| 3 | Germany | Germany |
| 4 | India | India |
| 5 | Japan | Japan |
| 6 | Korea | South Korea |
| 7 | PRChina | China |
| 8 | Taiwan | Taiwan |
| 9 | Thailand | Thailand |
| 10 | UK | United Kingdom |
| 11 | USA | United States |

Within each country, industries appear in this order:

| Industry position | Panel industry value | Industry |
|---|---|---|
| 1 | Materials | Materials |
| 2 | Industrials | Industrials |
| 3 | ConsDisc | Consumer discretionary |
| 4 | ConsStaple | Consumer staples |
| 5 | HealthCare | Healthcare |
| 6 | Financials | Financials |
| 7 | InfoTech | Information technology / communications |

The unit index is `7 * (country position - 1) + industry position`, starting at 1. Thus units 1–7 are Australia's industries in the order above, units 8–14 are Canada's, and units 71–77 are the United States'. These positions identify **rows** in the unit-level `Rho`, `Beta`, `Direct`, and `Indirect` CSV exports, and **columns** in `Impact_Estimate_Target` and `Impact_Estimate_Path` CSV exports. Impact-estimate rows represent successive network orders, beginning with order zero. In the two-column `Beta`, `Direct`, and `Indirect` exports, the columns are Target then Path. Aggregate `AvgRho`, `AvgBeta`, and `AvgNetworkEffects` exports have their own headers and do not use the 77-unit row mapping.

The country-level specification has 11 units in the same country order, using original `CountryID` values `1, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13`; it has no industry dimension.

MATLAB can drop units with missing return observations. The supplied outputs retain all 77 country-industry units (and all 11 country-level units), but if the input data or sample changes, verify the retained units before applying this mapping. The SAR plotting script obtains its country-industry labels from the panel's first-occurrence order.

### SAR figures

After all six main country-industry runs are complete, run:

```sh
Rscript "HetSAR/Country Industry/PlottingEffects_MASTER.R"
```

This reads the 2019 upstream and downstream main-result CSVs and writes Figures 6-13, 20-21, and 24-31 to `Figures`. The robustness and country-level specifications currently produce tables and CSV outputs but no separate manuscript figures.

## 6. Stage 4: run the local projections and plots

Each local-projection block follows the same sequence:

1. Run the MATLAB estimator.
2. Run the associated R plotting script.

The MATLAB scripts write IRF CSV files beside their inputs. The R scripts read those CSVs and write figures with 90-percent confidence bands to `Figures`.

### Industrial production

Run `Local Projections/Industrial Production LP/IndustrialProduction.m` in MATLAB, followed by:

```sh
Rscript "Local Projections/Industrial Production LP/PlotIndustrialProduction.R"
```

The output is Figure 5.

### VIX and global factor

Run these MATLAB files:

1. `Local Projections/VIX and Global Factor LPs/VIXLP_Persistence.m`
2. `Local Projections/VIX and Global Factor LPs/VIXLP_Monthly.m`
3. `Local Projections/VIX and Global Factor LPs/GlobalFactorLP_Monthly.m`

Then run:

```sh
Rscript "Local Projections/VIX and Global Factor LPs/LP_Analysis_VIX_Persistence.R"
Rscript "Local Projections/VIX and Global Factor LPs/LP_Analysis_Monthly_GlobalFactor.R"
Rscript "Local Projections/VIX and Global Factor LPs/LP_Analysis_Monthly_VIX_Global.R"
```

These scripts write Figures 14, 15, and 22, respectively.

### Producer prices

Run `Local Projections/PPI LPs/PPI.m` in MATLAB, followed by:

```sh
Rscript "Local Projections/PPI LPs/PlotPPI.R"
```

The MATLAB script estimates Japan, South Korea, and Germany. The R script writes Figures 16, 17, and 23.

## 7. Output checks

After a complete run, verify that:

- Both factor workbooks exist in `Chinese MP Shocks`.
- All four HetSAR `output` folders contain six direction/year sets of `AvgRho`, `AvgBeta`, `AvgNetworkEffects`, and optimization-diagnostics CSVs.
- The main country-industry output contains the 2019 unit-level Rho, AAK/LeSage direct and indirect, and impact-estimate CSVs needed by the plotter.
- Every expected figure listed in `Figures/figure_manifest.csv` exists.
- The local-projection CSVs and their corresponding PNG files have newer timestamps than the MATLAB and R scripts that generated them.

## 8. Preliminary audit notes before public release

1. **Do not run the legacy duplicate panel builder.** `HetSAR/Country Industry/BalancedPanelData_MAIN.R` is outside the current workflow and contains obsolete input names. The authoritative panel builder is `Data/Country Industry Returns/build_country_industry_panels.R`.
2. **Version pinning is incomplete.** The MATLAB environment is documented, but the package has no R lockfile or recorded R session information.
3. **Generated and source files are mixed.** Factor workbooks, MAT inputs, balanced panels, HetSAR outputs, IRF CSVs, and figures are included alongside source code. The final README should distinguish supplied inputs, reference outputs, and regenerated files.
4. **The SAR workflow is manual.** The 24 interactive HetSAR runs are not driven by a batch script.
5. **Final table assembly is not automated.** The package produces canonical result CSVs but does not yet assemble all manuscript tables from them.
6. **Minor release cleanup remains.** Remove `.DS_Store`, `.Rhistory`, and `Local Projections/Industrial Production LP/Rplots.pdf` after the final clean-location test.
7. **The MATLAB requirements note is incomplete.** `HetSAR/MATLAB_REQUIREMENTS.md` currently lists the three country-industry entry scripts but omits `HetSAR/Country Level/countrylevelhetsar.m`.

