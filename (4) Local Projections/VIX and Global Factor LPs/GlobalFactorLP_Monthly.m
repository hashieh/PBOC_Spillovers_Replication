 
%              Local Projections w/ IRFs Function
%
% Contents:      -Single and Two Stage LP
%                       -Two Stage LP w/ HAC First Stage F-Stat
%                       -IRFs
% Authors:       Harrison Shieh and Anirban Sanyal
% Works Cited:  Stock and Watson (2018) Replication Files; Some code
%               modified from their files.
%
% All errors are ours alone
% ----------------------------------------------------------------------- %
%
% Monthly global factor local projection.
% Outcome: global_factor_updated, standardized at source and used without
% further transformation or cumulation. Target and Path are divided by
% their sample SDs before estimation, so IRFs are already one-SD-shock responses.
% Six lags of [GlobalFactor, Target, Path, USTarget, USPath] enter as controls.
% For replication, we only use single stage w/ HAC errors.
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

% Restrict to January 2009 - December 2019 (132 monthly observations).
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

% Empirical SD of the shocks over the exact observation sample.
% Exported as shock_sd for documentation; no additional scaling is required in R.
Target_SD = std(Target);
Path_SD = std(Path);

% Scale contemporaneous shocks by their sample SDs without demeaning.
% The resulting IRFs are per one-SD shock.
Target_1SD = Target ./ Target_SD;
Path_1SD = Path ./ Path_SD;

% Clear temporary variables
clear opts tbl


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
% Set truncation parameter, m = (0.75*T)^(1/3), where T is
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
% GlobalFactor is the outcome. Lagged controls use the raw Target/Path
% series alongside USTarget and USPath; only the active shock is scaled.
y = [GlobalFactor Target Path USTarget USPath];
%Exog Only for DF Calculation
[a k] = size([Target Path]);
% 0 for level responses, 1 for cumulative responses. Global factor responses are not cumulated.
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
% alpha = 0.05 gives a nominal 90% two-sided HAC confidence interval.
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
% 0 for level responses, 1 for cumulative responses. Global factor responses are not cumulated.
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
% Long-format table used by LP_Analysis_Monthly_GlobalFactor.R:
% horizon, shock, beta, lower, upper, and shock_sd.
% Horizons are zero-indexed months (0 = same-period response).
% IRFs already correspond to one-SD shocks; do not multiply by shock_sd again.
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
