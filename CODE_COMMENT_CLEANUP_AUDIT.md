# Code Comment Cleanup Audit

## Purpose

This is a read-only audit of comments and commented-out code in the replication package. It identifies material that should be removed, condensed, or replaced before public release. Source attribution, methodological explanations, function interfaces, and comments needed to understand non-obvious calculations should remain.

No analysis or estimation code was changed as part of this audit.

## Priority 1: remove obsolete files and abandoned code

### 1. Remove the obsolete panel builder

**File:** `HetSAR/Country Industry/BalancedPanelData_MAIN.R`

This file is superseded by `Data/Country Industry Returns/build_country_industry_panels.R`. It contains old input names, old paths, commented transformations, and an unused alternative shock-standardization option. It should be removed or archived rather than cleaned line by line.

Material that demonstrates the problem includes:

- Lines 54 and 75: commented-out transformations.
- Lines 115-117: an optional shock-standardization branch that is not part of the final workflow.
- Vague internal labels such as `#For Export` and `#Full`.

### 2. Remove the abandoned blocks in every `sample_prep.m`

**Files:**

- `HetSAR/Country Industry/subroutines/sample_prep.m`
- `HetSAR/Country Industry (Robust Shock)/subroutines/sample_prep.m`
- `HetSAR/Country Industry (Truncated)/subroutines/sample_prep.m`
- `HetSAR/Country Level/subroutines/sample_prep.m`

Remove or replace:

- The opening description of obsolete inputs such as `data_spatial_16.mat`, `A_GO.mat`, and `TAU_sec.mat`.
- The February 2021 modification-history note.
- Commented residualization code around lines 74-76.
- Commented indexing code around lines 103-105 in the country-industry copies.
- The large abandoned IO, labor-share, and trade-cost implementation from approximately lines 109-217.
- The country-level note `%only touch A_IC and match with root file` and the associated old file alternatives.

Replace the opening block with a short description of the current task: preparing the balanced panel, selecting the network direction, and passing the selected raw IO matrix into the current SAR routines.

### 3. Remove the dead output calculations in all HetSAR entry scripts

**Files:**

- `HetSAR/Country Industry/mainresults.m`
- `HetSAR/Country Industry (Robust Shock)/robusthetsar.m`
- `HetSAR/Country Industry (Truncated)/truncatedhetsar.m`
- `HetSAR/Country Level/countrylevelhetsar.m`

Remove:

- The commented `aak_tshare` constructions.
- The old commented `net_Target`, `aakdirect`, and `aakindirect` calculations.
- Stray `%end` and `%Print out results` comments at the bottom.
- The stale instruction telling the user to change the bootstrap count at a particular line number.
- Most decorative separator blocks in the opening header.

Retain a concise header identifying the authors, Giovanni-Hale provenance, required inputs, observation-level Mammen bootstrap, fixed-seed multistart estimator, and exported results.

### 4. Remove unused extraction routines unless they are intentionally retained for provenance

The following routines are not called by active code. Their only references occur inside abandoned commented blocks in `sample_prep.m`:

- `matextract_fn.m`
- `tausec_extract_fn.m`

Both files appear in all four HetSAR `subroutines` directories. They should be removed from the public replication package or moved to an explicitly labeled archive. If retained, their duplicated and informal comments should be shortened.

## Priority 2: remove conversational and stale local-projection notes

### 5. Clean all top-level local-projection MATLAB scripts

**Files:**

- `Local Projections/Industrial Production LP/IndustrialProduction.m`
- `Local Projections/PPI LPs/PPI.m`
- `Local Projections/VIX and Global Factor LPs/VIXLP_Persistence.m`
- `Local Projections/VIX and Global Factor LPs/VIXLP_Monthly.m`
- `Local Projections/VIX and Global Factor LPs/GlobalFactorLP_Monthly.m`

Remove from all five files:

- The unfinished `To Do` list for FEVD and wild-bootstrap standard errors.
- Generic template instructions such as `Things to set up`.
- Repeated comments that simply restate obvious assignments such as `Shock Variable`, `Instrument`, or `Matrix of Exog Controls`.
- Commented `nr = size(xreg,2)` statements.
- Comments about constructing MATLAB plots when the canonical figures are produced by R.

#### File-specific removals

**`VIXLP_Monthly.m`**

- Remove `per instruction` and `matching what was asked for here` from the opening description.
- Remove the long discussion of old `RealSide_LP` scripts and `established precedent` around the confidence interval section.
- Replace the stale export reference to `PPI_Growth_IRF_Template.R` with the current R plotting script.
- Correct the associated `fprintf` string, which also names the obsolete template.

**`VIXLP_Persistence.m`**

- Remove `per instruction` from the zero-lag explanation.
- Remove `verified by reading through ... before writing this`.
- Remove the discussion of precedent from earlier PMI/IP comparisons.
- Remove data-pull-specific counts that can become stale while retaining the explanation that the horizon is selected dynamically.
- Replace the stale `PPI_Growth_IRF_Template.R` export reference and corresponding `fprintf` string.

**`GlobalFactorLP_Monthly.m`**

- Replace the long opening history with a concise description of the outcome, sample, controls, and shock scaling.
- Remove references to `PBOC_Factors_Truncated_FullSample.xlsx`, `create_vix_datasets.R`, and the old `VIX and GFC` directory, none of which are part of the public workflow.
- Replace the stale `PPI_Growth_IRF_Template.R` reference with the current global-factor plotting script.

**`PPI.m`**

- Remove the quoted sample-filter code from the unrelated VIX R script.
- Remove the commented residualization and HP-filter experiments.
- Remove the commented `clear opts tbl` and `nr` statements.
- Replace the obsolete `PPI_Growth_IRF_Template.R` reference with `PlotPPI.R`.

**`IndustrialProduction.m`**

- Remove the unfinished `To Do` list.
- Condense the generic date and parameter instructions.
- Remove the commented `nr` statements.
- Condense the export explanation to the current CSV schema and 0-indexed horizon convention.

## Priority 3: clean the remaining HetSAR subroutines

### 6. Remove abandoned alternatives from every `spregs_prep_fn.m`

**Files:** all four HetSAR copies of `subroutines/spregs_prep_fn.m`.

Remove:

- The commented TAU/labor-share weighting alternative.
- Commented `W_aut2` and `W_aut3` assignments.
- The internal note `for T7 change here`.
- The blank standalone `%` line.
- Header language claiming that the active routine incorporates TAU.

Keep the comments explaining missing-unit removal and row normalization.

### 7. Remove development notes from every `spregs_bs_fn.m`

**Files:** all four HetSAR copies of `subroutines/spregs_bs_fn.m`.

Remove:

- `will add the decomposition part later - once this works`.
- The commented finite-sample correction.
- The cryptic `get unbiased if no disturbance` note.

Keep the original-author attribution, Mammen-bootstrap citation, observation-level perturbation description, and bootstrap-seed explanation.

### 8. Remove commented alternatives from every `spregs_run_fn.m`

**Files:** all four HetSAR copies of `subroutines/spregs_run_fn.m`.

Remove:

- Commented assignments of `y_mat` and `shock_mat`.
- The commented annual-trend specification.

Generalize the asymptotic-inference comment. The function is used by all four specifications, so it should refer to the HetSAR entry scripts collectively rather than only to `mainresults.m`.

### 9. Remove speculative optimization notes from every `fn_ml_Npsi_NKbeta_Nsgmsq.m`

**Files:** all four HetSAR copies of `subroutines/fn_ml_Npsi_NKbeta_Nsgmsq.m`.

Remove the notes that the loop `can probably be eliminated` and that the routine `can probably be made faster`. Retain the original attribution, reference, disclaimer, parameter documentation, and mathematical comments unless a later licensing review requires different treatment.

## Priority 4: simplify notebook-style R comments

### 10. Simplify `PanelRegression_Table4.R`

**File:** `HetSAR/Table 4 Initial/PanelRegression_Table4.R`

Remove:

- `#Check dates`
- `#Check`

Replace informal headings such as `#Import in Returns Data`, `#Change Date`, and `#Drop what I don't need` with concise section headings. Retain comments explaining the bootstrap sampling unit, fixed-effects specifications, and mean-group estimator.

## Comments that should remain

The following comments are useful for public replication and should generally remain:

- Original-author and source-code attribution.
- References to Giovanni-Hale, Aquaro-Bailey-Pesaran, Mammen, Stock-Watson, and other methodological sources.
- Function input/output documentation.
- The definitions and ordering of the LeSage-Pace and AAK decompositions.
- The direction-specific IO transformation and row-normalization explanation.
- The fixed multistart seed and objective-selection explanation.
- The observation-level bootstrap description.
- Comments explaining shock standardization, outcome transformations, horizon indexing, or non-obvious sample restrictions.

## Scripts that are already reasonably clean

No material conversational or abandoned comments were found in:

- The MP-shock R scripts.
- The current country-industry and country-level panel builders.
- The IO-table construction scripts.
- The figure-construction and R plotting scripts.
- `decomposition_vec_fn.m`.
- `fn_varml_sandwich_Npsi_NKbeta_Nsgmsq.m`.
- The local-projection helper functions, although some spelling and interface-documentation improvements could be made later.

## Recommended cleanup sequence

1. Remove obsolete files and fully unreachable routines.
2. Remove large commented-out code blocks.
3. Remove conversational and stale local-projection notes.
4. Condense repetitive headers and section labels.
5. Preserve or improve methodological documentation and attribution.
6. Run a clean-location replication test after the comment-only cleanup to confirm that no executable lines were accidentally altered.
