 
%              Local Projection w/ IRFs Function
%
% Contents:      -Single and Two Stage LP
%                       -Two Stage LP w/ HAC First Stage F-Stat
%                       -IRFs
% To Do:            - Add FEVD
%                       - Add Wild Bootstrap SE
% Authors:       Harrison Shieh and Anirban Sanyal
% Works Cited:  Stock and Watson (2018) Replication Files; Some code
%               modified from their files.
%
% All errors are ours alone
% ----------------------------------------------------------------------- %
%
% VARIANT: Monthly Global Factor local projection. Direct analog of
% VIXLP_Monthly.m in this same folder, with the outcome swapped from
% vix_monthly_avg to global_factor_updated -- everything else (sample,
% shocks, controls, lags, HAC/truncation settings, CI level) is identical.
%
% Outcome: global_factor_updated (the "Standardized" / updated 1980-2024
% global factor series from GlobalFactor.xlsx, sheet "Standardized",
% already merged into monthly_vix_global_pboc.csv by create_vix_datasets.R
% as global_factor_updated). This series is already standardized (unit
% variance, imposed over its own full original sample) at the source, so
% -- unlike the PPI/IP log-outcome scripts -- no additional transformation
% (no logs, no /100, no re-standardizing to the 2009-2019 subsample) is
% applied here. The IRF beta is therefore directly interpretable as
% "change in the Global Factor, in standard-deviation units."
% Shock: Target and Path (PBOC), one at a time, contemporaneous. Target and
% Path come from PBOC_Factors_Truncated_FullSample.xlsx (sheet
% Monthly_Factors) in the root "VIX and GFC" folder -- same source used for
% VIXLP_Monthly.m -- already merged into monthly_vix_global_pboc.csv as
% pboc_target / pboc_path.
% Controls (matching VIXLP_Monthly.m's lagged_controls set): lags 1..6 of
% the FULL system [GlobalFactor, Target, Path, USTarget, USPath]. No
% contemporaneous controls.
% Shock scaling: Target and Path are standardized by their own empirical SD
% (over the exact 132-obs 2009-2019 estimation sample) BEFORE entering the
% regression as the shock variable (x/z below) -- i.e. Target_1SD =
% Target/Target_SD, Path_1SD = Path/Path_SD. This makes beta directly
% interpretable as "GlobalFactor response, in SD units, to a 1-SD Target/
% Path shock" with no post-hoc rescaling needed in R (unlike VIXLP_Monthly.m,
% which exports raw per-1pp betas plus a 'shock_sd' column for R to multiply
% through). Target_SD/Path_SD are still exported alongside the IRFs, purely
% for provenance/documentation of the scale used -- they are NOT meant to be
% multiplied into beta again downstream.
% ----------------------------------------------------------------------- %

%% -----  Preliminaries ---.
rng(284118);

clear all;
small = 1.0e-10;
big = 1.0e+5;
clc

% -----  File Directories ---.
ProjectDir = fileparts(mfilename('fullpath'));
if isempty(ProjectDir)
    ProjectDir = pwd;
end
FunctionDir = fullfile(ProjectDir,'Functions');
addpath(FunctionDir)


% ----- Import Data ----
% monthly_vix_global_pboc.csv lives alongside this script.
data_file = fullfile(ProjectDir,'monthly_vix_global_pboc.csv');
opts = detectImportOptions(data_file);
opts = setvartype(opts, 'date', 'datetime');
tbl = readtable(data_file, opts);

% Restrict to 2009:1 - 2019:12 (132 monthly obs), matching VIXLP_Monthly.m
% and the PBOC 2009-2019 estimation sample:
tbl = tbl(tbl.date >= datetime(2009,1,1) & tbl.date <= datetime(2019,12,1), :);
tbl = sortrows(tbl, 'date');
assert(height(tbl) == 132, 'Expected 132 monthly observations after date filter, got %d.', height(tbl));

% Convert to output type
Date = tbl.date;
GlobalFactor = tbl.global_factor_updated;
USTarget = tbl.us_target;
USPath = tbl.us_path;
Target = tbl.pboc_target;
Path = tbl.pboc_path;

% Empirical SD of each shock series, computed once over the exact 132-obs
% 2009-2019 estimation sample. Exported alongside the IRFs (as 'shock_sd')
% purely for documentation/provenance of the scale used below.
Target_SD = std(Target);
Path_SD = std(Path);

% Standardized shock series (mean unchanged, scaled to unit SD): a 1-unit
% change in Target_1SD/Path_1SD IS a 1-SD change in the original Target/
% Path series. Used as the shock variable (x/z) in place of raw Target/Path
% below, so the estimated IRF is directly "GlobalFactor response, in SD
% units, per 1-SD Target/Path shock" -- no post-hoc rescaling required.
Target_1SD = Target ./ Target_SD;
Path_1SD = Path ./ Path_SD;

% Clear temporary variables
clear opts tbl

% Doing Work

% -----  Set Date ---
%This is only for indexing, does not have to line up if you have
%non-sequential dates, ie: periodic daily announcements. Just match up the
%the number of "dates" with the number of "observations".
[dnobs,calvec,calds] = calendar_make([2009 1],[2019 12],12);

% -----  LP Parameter Set Up ---
%
% Things to set up:
%
% Select impulse horizon, h
% Select number of lags, nlag
% Set homoskedastic or heteroskedastic errors (TRUE for homosked, FALSE
% otherwise)
% Set truncation parameter. Use rule of thumb, m = 0.75T^(1/3), where T is
% height(Y), or the number of observations.
% Kernel type -- default to triangular (1). Set (2) if you want rectangular
% Two Stage LP or Simple LP

% -----  Lag and Horizon; Simple or LP-IV ---
h = 12;      % matches VIXLP_Monthly.m's horizons 0:12
nlag = 6;    % matches VIXLP_Monthly.m's 6-month lag
TSLS = false;

%% Target Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Target_1SD;
%Shock Variable
x = Target_1SD;
%Observables
% GlobalFactor is the outcome of interest; Target/Path/USTarget/USPath (raw,
% unstandardized -- only the contemporaneous shock arm x/z is standardized)
% are the lagged-control set (own lags of outcome and shock are added
% automatically by the lag-of-full-system xcontrol loop below). Using raw
% Target/Path here vs. standardized has no effect on the reported IRF: OLS
% is invariant to rescaling a control regressor, and these lagged-control
% columns are separate from the contemporaneous shock x/z above.
y = [GlobalFactor Target Path USTarget USPath];
%Exog Only for DF Calculation
[a k] = size([Target Path]);
%Observables Difference Indicator (0 for levels, 1 for first diff)
%GlobalFactor is already a standardized level series (no cumulation, no
%differencing), so every column is 0 here, same as VIXLP_Monthly.m.
delY = [0 0 0 0 0];


% -----  Set Up IRF Matrix ---

irf_mat = NaN(h+1,size(y,2));    % Matrix for storing IRFS
irf_mat_se = NaN(h+1,size(y,2)); % IRF Standard errors (from HAC)
irf_mat_smpl = NaN(h+1,2);           % First and Last observation in Sample
%Matrix of Exog Controls
tmp = [y];
xcontrol = ones(dnobs,1);
for i = 1:nlag
    xcontrol = [xcontrol lag(tmp,i)];
end;
xreg = [x xcontrol];
zreg = [z xcontrol];
% nr = size(xreg,2);


% -----  Errors, Truncation, Kernel ---

HomSked = false;
constant = false;
truncation = round((0.75*size(y,1))^(1/3),0);
ikern = 1;

% -----  Only for Bootstrap SE ---------

M = 1; % Bootstrap iterations
type = "normal"; % For simple non-parametric bootstrap
% alpha = 0.05 -> tcrit = tinv(alpha,df) has magnitude tinv(1-alpha,df), so
% the resulting band is (1-2*alpha) = 90% two-sided, matching
% VIXLP_Monthly.m's CI level. Bands here are parametric HAC (same estimator
% as VIXLP_Monthly.m), not wild-bootstrap.
alpha = 0.05;
se_type = 1;

% -----  Run The Local Projection ---
[irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type);

% -----  Capture for CSV export (R/ggplot) ---
% Column 1 of irf_lp_est/irf_mat_L/irf_mat_U is the response of the outcome
% variable (GlobalFactor, first entry of y) to this shock -- same series
% plotted below. Stored here because irf_lp_est/irf_mat_L/irf_mat_U get
% overwritten by the Path Shock section's LP_Function call further down.
TargetShock_est = irf_lp_est(:,1);
TargetShock_L   = irf_mat_L(:,1);
TargetShock_U   = irf_mat_U(:,1);

% -----  Plot The Local Projection ---

horizon = (1:1:(h+1))';
zero = 0*irf_mat_U(:,1);
tiledlayout(2,1)
nexttile
plot(horizon,irf_lp_est(:,1), 'black', horizon, irf_mat_U(:,1), 'black --', horizon, irf_mat_L(:,1), '--black', horizon, zero, 'black', 'LineWidth', 1.5)
ax = gca;
  ax.XAxis.FontSize = 14;
    ax.YAxis.FontSize = 14;
xlabel('Horizon','FontSize', 14)
ylabel('Global Factor (Std. Dev.)','FontSize', 14)
title('Persistence of 1-SD Target Shock on Monthly Global Factor','FontSize', 16);
xlim([1 (h+1)])
%% Path Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Path_1SD;
%Shock Variable
x = Path_1SD;
%Observables
y = [GlobalFactor Target Path USTarget USPath];
%Exog Only for DF Calculation
[a k] = size([Path Target]);
%Observables Difference Indicator (0 for levels, 1 for first diff)
delY = [0 0 0 0 0];


% -----  Set Up IRF Matrix ---

irf_mat = NaN(h+1,size(y,2));    % Matrix for storing IRFS
irf_mat_se = NaN(h+1,size(y,2)); % IRF Standard errors (from HAC)
irf_mat_smpl = NaN(h+1,2);           % First and Last observation in Sample
%Matrix of Exog Controls
tmp = [y];
xcontrol = ones(dnobs,1);
for i = 1:nlag;
    xcontrol = [xcontrol lag(tmp,i)];
end;
xreg = [x xcontrol];
zreg = [z xcontrol];
% nr = size(xreg,2);



% -----  Run The Local Projection ---
[irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type);

% -----  Capture for CSV export (R/ggplot) ---
PathShock_est = irf_lp_est(:,1);
PathShock_L   = irf_mat_L(:,1);
PathShock_U   = irf_mat_U(:,1);

% -----  Plot The Local Projection ---

nexttile
plot(horizon,irf_lp_est(:,1), 'black', horizon, irf_mat_U(:,1), 'black --', horizon, irf_mat_L(:,1), '--black', horizon, zero, 'black', 'LineWidth', 1.5)
ax = gca;
  ax.XAxis.FontSize = 14;
    ax.YAxis.FontSize = 14;
xlabel('Horizon','FontSize', 14);
ylabel('Global Factor (Std. Dev.)','FontSize', 14)
title('Persistence of 1-SD Path Shock on Monthly Global Factor','FontSize', 16);
xlim([1 (h+1)]);

%% ----- Export IRF results for R/ggplot -----
% Long-format table matching the "Required columns" documented at the top of
% PPI_Growth_IRF_Template.R: horizon, beta, lower, upper, shock. horizon is
% 0-indexed (0 = same-period response, ... , h = h periods post-shock).
% beta/lower/upper are ALREADY per-1-SD-shock responses (the shock variable
% x/z was standardized before estimation, see Target_1SD/Path_1SD above) --
% do NOT multiply by shock_sd again downstream. shock_sd is exported purely
% for documentation of the SD used to construct the standardized shock.
horizon_out = (0:h)';

export_tbl = table( ...
    [horizon_out; horizon_out], ...
    [repmat({'Target'}, h+1, 1); repmat({'Path'}, h+1, 1)], ...
    [TargetShock_est; PathShock_est], ...
    [TargetShock_L; PathShock_L], ...
    [TargetShock_U; PathShock_U], ...
    [repmat(Target_SD, h+1, 1); repmat(Path_SD, h+1, 1)], ...
    'VariableNames', {'horizon','shock','beta','lower','upper','shock_sd'});

outfile = fullfile(ProjectDir,'LP_IRF_monthly_GlobalFactor_matlab.csv');
writetable(export_tbl, outfile);
fprintf('Wrote %s (%d rows) for R/ggplot plotting via LP_Analysis_Monthly_GlobalFactor.R.\n', outfile, height(export_tbl));
