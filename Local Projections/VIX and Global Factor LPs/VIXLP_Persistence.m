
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
% VARIANT: VIX persistence local projection, mirroring
% LP_Analysis_VIX_Persistence.R exactly.
%
% Outcome: dvix (daily), the VIX close each calendar day minus the previous
% available VIX close before the most recent PBOC announcement. Level, not
% cumulated -- delY=0, matching R's cumulative=FALSE.
% Shock: Target and Path (PBOC), one at a time, contemporaneous. Target/Path
% are ~0 on non-announcement days and only take a nonzero value on the
% announcement day itself (same sparse daily series R uses).
% Controls: NONE. R's lp_wild is called with p = 0 and controls = NULL, and
% its lag-construction loop is guarded by `if (p > 0)`, so with p=0 no lags
% of the outcome, the shock, or the other shock are added at all -- the
% regression really is just dvix_(t+h) on the contemporaneous shock plus a
% constant. This script matches that: nlag = 0 below, so the xcontrol loop
% contributes nothing beyond the constant column, per instruction ("for
% persistence vix, use 0 lag").
% Horizon: R sets horizons <- 0:median_announcement_spacing, computed
% dynamically from the data (median number of calendar days between
% consecutive unique PBOC announcement dates in the 2009-2019 sample). This
% script recomputes that same median dynamically below (h is NOT
% hardcoded), so it stays correct if vix_daily_persistence.csv is ever
% refreshed. As of this data pull: 159 unique announcement dates in-sample,
% median spacing = 15 calendar days -> h = 15 (16 horizons, 0:15).
% No robust/NOSCBOJ toggle -- vix_daily_persistence.csv does not carry a
% Target_robust/Path_robust variant.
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

% Restrict to 2009:1:1 - 2019:12:31 (daily obs), matching the sample filter
% in LP_Analysis_VIX_Persistence.R:
%   df <- df[df$date >= as.Date("2009-01-01") & df$date <= as.Date("2019-12-31"), ]
tbl = tbl(tbl.date >= datetime(2009,1,1) & tbl.date <= datetime(2019,12,31), :);
tbl = sortrows(tbl, 'date');

% Convert to output type
Date = tbl.date;
AnnouncementDate = tbl.announcement_date;
Target = tbl.pboc_target;
Path = tbl.pboc_path;
dVIX = tbl.dvix;

% Empirical SD of each shock series -- computed over ANNOUNCEMENT DAYS ONLY
% (nonzero values), not the full sparse daily series. Target/Path are ~0 on
% the ~3,859 non-announcement days out of 4,017 total, so std() over the
% full series would understate the typical size of an actual PBOC surprise
% by about 5x (~0.9bp/~0.6bp full-sample vs ~4.7bp/~3.1bp announcement-day,
% as of this data pull). Exported as 'shock_sd' for the R plotting script's
% 1-SD-scaled companion set.
Target_SD = std(Target(Target ~= 0));
Path_SD = std(Path(Path ~= 0));

% Clear temporary variables
clear opts tbl

% Doing Work

% -----  Set Date ---
% calendar_make.m is built for monthly (nper-periods-per-year) calendars.
% This is daily, announcement-driven data with irregular spacing, and per
% the standard note elsewhere in this template ("does not have to line up
% if you have non-sequential dates, ie: periodic daily announcements -- just
% match up the number of 'dates' with the number of 'observations'"), a
% simple sequential index is used instead of calendar_make.
dnobs = height(Date);
calvec = (1:dnobs)';

% -----  Median PBOC announcement spacing (sets horizon h) ---
% Mirrors LP_Analysis_VIX_Persistence.R's dynamic
% horizons <- 0:median_announcement_spacing calculation exactly, rather than
% hardcoding a horizon count.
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
% Set truncation parameter. Use rule of thumb, m = 0.75T^(1/3), where T is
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
% dvix is the only outcome of interest here -- R's regression has no other
% regressors at all when p=0 (no lags of dvix, no lags of Target/Path), so
% y is a single column, unlike the "full system" y used in the monthly
% scripts. (LP_Function.m handles size(y,2)==1 without any special casing --
% verified by reading through the iseries loop before writing this.)
y = dVIX;
%Exog Only for DF Calculation
[a k] = size(Target);
%Observables Difference Indicator (0 for levels, 1 for first diff)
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
% nlag = 0 above means this loop never executes -- xcontrol is just the
% constant column, matching R's zero-lag, zero-control specification.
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
% alpha = 0.05 -> (1-2*alpha) = 90% two-sided band via tinv(alpha,df),
% matching R's ci_level <- 0.90. R uses a block wild bootstrap (block = 7,
% i.e. weekly blocks) for its bands; this script uses the same parametric
% HAC/Newey-West CI as every other script in this project, so point
% estimates are the comparable quantity, not the exact band width -- same
% precedent as the monthly VIX script and the earlier PMI/IP comparisons.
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
%Observables Difference Indicator (0 for levels, 1 for first diff)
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
% Long-format table matching the "Required columns" documented at the top of
% PPI_Growth_IRF_Template.R: horizon, beta, lower, upper, shock. horizon is
% 0-indexed calendar days since announcement (0 = announcement day itself).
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
