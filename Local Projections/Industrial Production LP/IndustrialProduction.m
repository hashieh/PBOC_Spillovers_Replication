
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
% Outcome variable: Industrial production.
% IP is divided by 100 before estimation and accumulated across horizons.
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
% Setup the Import Options and import the data
opts = spreadsheetImportOptions("NumVariables", 20);

% Specify sheet and range
% Sample restricted to 2009:1 - 2019:12 (132 monthly obs). Row 33 of the
% sheet is 2009-01-01 (row 2 = 2006-06-01 = start of the full series);
% row 164 is still 2019-12-01.
opts.Sheet = "Monthly Surprise";
opts.DataRange = "A33:T164";

% Specify column names and types
opts.VariableNames = ["Date", "Target", "Path", "CPI", "IP", "EX", "XU", "PI", "Y", "M2", "DR007", "RRR", "Policy", "PMI", "PMIExport", "PMIImport", "CCI", "CCI_Expectations", "lnCommodity", "lnOil"];
opts.VariableTypes = ["datetime", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double", "double","double","double", "double", "double", "double", "double", "double"];

% Specify variable properties
opts = setvaropts(opts, "Date", "InputFormat", "");

% Import the data
data_file = fullfile(ProjectDir,'RealSide.xlsx');
tbl = readtable(data_file, opts, "UseExcel", false);

% Convert to output type
Date = tbl.Date;
Target = tbl.Target;
Path = tbl.Path;
CPI = tbl.CPI;
IP = tbl.IP;
EX = tbl.EX;
XU = tbl.XU;
PI = tbl.PI;
Y = tbl.Y;
M2 = tbl.M2;
DR007 = tbl.DR007
RRR = tbl.RRR
Policy = tbl.Policy
PMI = tbl.PMI
PMIExport = tbl.PMIExport
PMIImport = tbl.PMIImport
CCI = tbl.CCI
CCIExpect = tbl.CCI_Expectations
lnCommodity = tbl.lnCommodity
lnOil = tbl.lnOil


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
h = 11;
nlag = 6;
TSLS = false;

% Empirical SD of the shocks over the exact 132-observation sample.
% Exported alongside the IRFs (as 'shock_sd') so the R plotting script can
% rescale the raw per-1pp responses to per-1-SD-shock responses without
% needing separate data access or risking a different sample window.
Target_SD = std(Target);
Path_SD = std(Path);

%% Target Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Target;
%Shock Variable
x = Target;
%Observables
%IP is the outcome of interest; CPI/lnCommodity are the normal log-diff
%controls; Target/Path are levels (factor scores).
y = [IP/100 CPI lnCommodity Target Path];
%Exog Only for DF Calculation
[a k] = size([Target Path]);
%Observables Difference Indicator (0 for levels, 1 for first diff)
%Set 0 for variables you have already kept as levels and 1 for variables
%that are set as first differenced. Persistence transform => levels
%IP = 1 because the IP log-difference is accumulated across horizons.
%CPI = 1, lnOil = 1 (log-diff series); Target = 0, Path = 0 (levels)
delY = [1 1 1 0 0];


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
alpha = 0.05; 
se_type = 1;

% -----  Run The Local Projection ---
[irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type);

% -----  Capture for CSV export (R/ggplot) ---
% Column 1 of irf_lp_est/irf_mat_L/irf_mat_U is the response of the outcome
% variable (first entry of y) to this shock -- same series plotted below.
% Stored here because irf_lp_est/irf_mat_L/irf_mat_U get overwritten by the
% Path Shock section's LP_Function call further down.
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
ylabel('Percent Change','FontSize', 14)
title('Persistence of Target Shock on Industrial Production (YoY Growth)','FontSize', 16);
xlim([1 (h+1)])
%% Path Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Path;
%Shock Variable
x = Path;
%Observables
% CPI, lnCommodity, Target, and Path are the paper controls; IP is the outcome.
y = [IP/100 CPI  lnCommodity Target Path];
%Exog Only for DF Calculation
[a k] = size([Path Target]);
%Observables Difference Indicator (0 for levels, 1 for first diff)
%Set 0 for variables you have already kept as levels and 1 for variables
%that are set as first differenced
delY = [1 1 1 0 0];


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
ylabel('Percent Change','FontSize', 14)
title('Persistence of Path Shock on Industrial Production (YoY Growth)','FontSize', 16);
xlim([1 (h+1)]);

%% ----- Export IRF results for R/ggplot -----
% Long-format table used by PlotIndustrialProduction.R: horizon, beta, lower,
% upper, shock, and shock_sd. horizon is
% 0-indexed (0 = same-period response, ... , h = h periods post-shock) --
% note this is one less than the (1:1:(h+1)) index used for the MATLAB plots
% above, which labels the x-axis 1..(h+1) purely for display purposes; the
% underlying LP_Function output is the same h+1 horizons either way.
horizon_out = (0:h)';

export_tbl = table( ...
    [horizon_out; horizon_out], ...
    [repmat({'Target'}, h+1, 1); repmat({'Path'}, h+1, 1)], ...
    [TargetShock_est; PathShock_est], ...
    [TargetShock_L; PathShock_L], ...
    [TargetShock_U; PathShock_U], ...
    [repmat(Target_SD, h+1, 1); repmat(Path_SD, h+1, 1)], ...
    'VariableNames', {'horizon','shock','beta','lower','upper','shock_sd'});

outfile = fullfile(ProjectDir,'LP_IRF_IndustrialProduction_matlab.csv');
writetable(export_tbl, outfile);
fprintf('Wrote %s (%d rows) for R/ggplot plotting via PlotIndustrialProduction.R.\n', outfile, height(export_tbl));
