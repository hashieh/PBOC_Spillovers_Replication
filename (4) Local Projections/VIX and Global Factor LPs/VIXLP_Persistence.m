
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
% Daily VIX persistence local projection.
% Outcome: dvix, the VIX close relative to the pre-announcement VIX close;
% responses are not cumulated. Target and Path are estimated separately
% with a constant and no lagged controls.
% The horizon is the median calendar-day spacing between announcement dates.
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
% vix_daily_persistence.csv lives alongside this script.
data_file = fullfile(ProjectDir,'vix_daily_persistence.csv');
opts = detectImportOptions(data_file);
opts = setvartype(opts, {'date','announcement_date'}, 'datetime');
tbl = readtable(data_file, opts);

% Restrict to January 1, 2009 - December 31, 2019 (daily observations).
tbl = tbl(tbl.date >= datetime(2009,1,1) & tbl.date <= datetime(2019,12,31), :);
tbl = sortrows(tbl, 'date');

% Convert to output type
Date = tbl.date;
AnnouncementDate = tbl.announcement_date;
Target = tbl.pboc_target;
Path = tbl.pboc_path;
dVIX = tbl.dvix;

% Empirical SD of each shock over its nonzero observations only.
% The R plotting script uses shock_sd to scale IRFs to one-SD shocks.
Target_SD = std(Target(Target ~= 0));
Path_SD = std(Path(Path ~= 0));

% Clear temporary variables
clear opts tbl


% -----  Set Date ---
% Use a sequential index for the daily observations.
dnobs = height(Date);
calvec = (1:dnobs)';

% -----  Median PBOC announcement spacing (sets horizon h) ---
% Set h using the median calendar-day spacing between announcement dates.
ann_dates = sort(unique(AnnouncementDate));
ann_spacing_days = days(diff(ann_dates));
median_spacing = round(median(ann_spacing_days));
fprintf('N unique PBOC announcement dates in sample: %d\n', numel(ann_dates));
fprintf('Median announcement spacing (calendar days): %d\n', median_spacing);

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
h = median_spacing; % dynamic -- see note above (15 as of this data pull)
nlag = 0;            % per instruction: 0 lag for persistence VIX
TSLS = false;

%% Target Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Target;
%Shock Variable
x = Target;
%Observables
% dvix is the outcome; there are no lagged controls in this specification.
y = dVIX;
%Exog Only for DF Calculation
[a k] = size(Target);
% 0 for level responses, 1 for cumulative responses. VIX responses are not cumulated.
delY = 0;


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
% With zero lags, xcontrol contains only the constant.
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
xlabel('Calendar Days Since Announcement','FontSize', 14)
ylabel('VIX Points','FontSize', 14)
title('Persistence of Target Shock on VIX (Daily)','FontSize', 16);
xlim([1 (h+1)])
%% Path Shock
% -----  Exogenous Variables + Shock Variable Settings ---
%Instrument (If 2SLS)
z = Path;
%Shock Variable
x = Path;
%Observables
y = dVIX;
%Exog Only for DF Calculation
[a k] = size(Path);
% 0 for level responses, 1 for cumulative responses. VIX responses are not cumulated.
delY = 0;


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
xlabel('Calendar Days Since Announcement','FontSize', 14);
ylabel('VIX Points','FontSize', 14)
title('Persistence of Path Shock on VIX (Daily)','FontSize', 16);
xlim([1 (h+1)]);

%% ----- Export IRF results for R/ggplot -----
% Long-format table used by LP_Analysis_VIX_Persistence.R:
% horizon, shock, beta, lower, upper, and shock_sd.
% Horizons are zero-indexed days (0 = announcement day).
horizon_out = (0:h)';

export_tbl = table( ...
    [horizon_out; horizon_out], ...
    [repmat({'Target'}, h+1, 1); repmat({'Path'}, h+1, 1)], ...
    [TargetShock_est; PathShock_est], ...
    [TargetShock_L; PathShock_L], ...
    [TargetShock_U; PathShock_U], ...
    [repmat(Target_SD, h+1, 1); repmat(Path_SD, h+1, 1)], ...
    'VariableNames', {'horizon','shock','beta','lower','upper','shock_sd'});

outfile = fullfile(ProjectDir,'LP_IRF_VIX_persistence_matlab.csv');
writetable(export_tbl, outfile);
fprintf('Wrote %s (%d rows) for R/ggplot plotting via PPI_Growth_IRF_Template.R.\n', outfile, height(export_tbl));
