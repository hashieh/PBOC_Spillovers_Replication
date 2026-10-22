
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
% VARIANT: Monthly VIX local projection, mirroring the controls/sample used
% in LP_Analysis_Monthly_VIX_Global.R (VIX-only, per instruction -- that R
% file also covers global_factor_updated, but this script deliberately does
% not, matching what was asked for here).
%
% Outcome: vix_monthly_avg (VIX, monthly average level -- not
% differenced/cumulated, delY=0, same treatment R gives it via
% cumulative=FALSE).
% Shock: Target and Path (PBOC), one at a time, contemporaneous.
% Controls (matching R's lagged_controls = c(other_shock, "us_target",
% "us_path"), with lags of the outcome and of the active shock itself added
% automatically by R's lp_wild whenever p>0): lags 1..6 of the FULL system
% [VIX, Target, Path, USTarget, USPath]. No contemporaneous controls (R's
% `controls` argument is NULL).
% No robust/NOSCBOJ toggle here -- monthly_vix_global_pboc.csv does not
% carry a Target_robust/Path_robust variant, unlike RealSide.xlsx.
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

% Restrict to 2009:1 - 2019:12 (132 monthly obs), matching the sample filter
% in LP_Analysis_Monthly_VIX_Global.R:
%   df <- df[df$date >= as.Date("2009-01-01") & df$date <= as.Date("2019-12-01"), ]
%   stopifnot(nrow(df) == 132)
tbl = tbl(tbl.date >= datetime(2009,1,1) & tbl.date <= datetime(2019,12,1), :);
tbl = sortrows(tbl, 'date');
assert(height(tbl) == 132, 'Expected 132 monthly observations after date filter, got %d.', height(tbl));

% Convert to output type
Date = tbl.date;
VIX = tbl.vix_monthly_avg;
USTarget = tbl.us_target;
USPath = tbl.us_path;
Target = tbl.pboc_target;
Path = tbl.pboc_path;

% Empirical SD of each shock series, computed once over the exact 132-obs
% 2009-2019 estimation sample (same Target/Path used as regressors below).
% Exported alongside the IRFs (as 'shock_sd') so the R plotting script can
% rescale the raw per-1pp responses to per-1-SD-shock responses without
% needing separate data access.
Target_SD = std(Target);
Path_SD = std(Path);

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
h = 12;      % matches R's horizons <- 0:12
nlag = 6;    % matches R's p_lags <- 6 (per instruction: 6-month lag)
TSLS = false;

%% Target Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Target;
%Shock Variable
x = Target;
%Observables
% VIX is the outcome of interest; Target/Path/USTarget/USPath are the R
% script's lagged-control set (own lags of outcome and shock are added
% automatically by both R's lp_wild and MATLAB's lag-of-full-system xcontrol
% loop below).
y = [VIX Target Path USTarget USPath];
%Exog Only for DF Calculation
[a k] = size([Target Path]);
%Observables Difference Indicator (0 for levels, 1 for first diff)
%Set 0 for variables you have already kept as levels and 1 for variables
%that are set as first differenced. R's cumulative = FALSE for this
%regression -> no cumulation, so every column is 0 here.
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
% the resulting band is (1-2*alpha) = 90% two-sided, matching R's
% ci_level <- 0.90. (Recall alpha=0.10 gives an 80% band in this same
% tinv(alpha,df) convention -- see RealSide_LP.m / RealSide_LP_PMIGeneral.m
% for that case.) R's bands are wild-bootstrap, not parametric HAC, so exact
% numerical agreement isn't expected -- only the confidence LEVEL is matched
% here, per established precedent elsewhere in this project.
alpha = 0.05;
se_type = 1;

% -----  Run The Local Projection ---
[irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type);

% -----  Capture for CSV export (R/ggplot) ---
% Column 1 of irf_lp_est/irf_mat_L/irf_mat_U is the response of the outcome
% variable (VIX, first entry of y) to this shock -- same series plotted
% below. Stored here because irf_lp_est/irf_mat_L/irf_mat_U get overwritten
% by the Path Shock section's LP_Function call further down.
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
ylabel('VIX Points','FontSize', 14)
title('Persistence of Target Shock on Monthly VIX','FontSize', 16);
xlim([1 (h+1)])
%% Path Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Path;
%Shock Variable
x = Path;
%Observables
y = [VIX Target Path USTarget USPath];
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
ylabel('VIX Points','FontSize', 14)
title('Persistence of Path Shock on Monthly VIX','FontSize', 16);
xlim([1 (h+1)]);

%% ----- Export IRF results for R/ggplot -----
% Long-format table matching the "Required columns" documented at the top of
% PPI_Growth_IRF_Template.R: horizon, beta, lower, upper, shock. horizon is
% 0-indexed (0 = same-period response, ... , h = h periods post-shock).
horizon_out = (0:h)';

export_tbl = table( ...
    [horizon_out; horizon_out], ...
    [repmat({'Target'}, h+1, 1); repmat({'Path'}, h+1, 1)], ...
    [TargetShock_est; PathShock_est], ...
    [TargetShock_L; PathShock_L], ...
    [TargetShock_U; PathShock_U], ...
    [repmat(Target_SD, h+1, 1); repmat(Path_SD, h+1, 1)], ...
    'VariableNames', {'horizon','shock','beta','lower','upper','shock_sd'});

outfile = fullfile(ProjectDir,'LP_IRF_monthly_VIX_matlab.csv');
writetable(export_tbl, outfile);
fprintf('Wrote %s (%d rows) for R/ggplot plotting via PPI_Growth_IRF_Template.R.\n', outfile, height(export_tbl));
