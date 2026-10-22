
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
% Monthly manufacturing PPI local projections for China, Germany, the UK,
% Japan, and South Korea. Target and Path shocks are estimated separately
% using the same three-lag system containing PPI, both PBOC shocks, CNY/USD,
% the Wu-Xia US shadow rate, and global oil prices.
% ----------------------------------------------------------------------- %

%% -----  Preliminaries ---.
rng(284118,'twister');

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
% Consolidated.csv lives alongside this script.
data_file = fullfile(ProjectDir,'Consolidated.csv');
opts = detectImportOptions(data_file);
opts = setvartype(opts, 'date', 'datetime');
tbl = readtable(data_file, opts);
tbl.date.Year = tbl.date.Year + 2000;

name1 = tbl.Properties.VariableNames;

% Restrict to 2009:1 - 2019:12 (132 monthly obs), matching the sample filter
% in LP_Analysis_Monthly_VIX_Global.R:
%   df <- df[df$date >= as.Date("2009-01-01") & df$date <= as.Date("2019-12-01"), ]
%   stopifnot(nrow(df) == 132)
tbl = tbl(tbl.date >= datetime(2009,1,1) & tbl.date <= datetime(2019,12,1), :);
tbl = sortrows(tbl, 'date');
assert(height(tbl) == 132, 'Expected 132 monthly observations after date filter, got %d.', height(tbl));

% Convert to output type
Date = tbl.date;
FX = tbl.FX;
Shadow = tbl.Shadow;
Target = tbl.Target;
Path = tbl.Path;
dlnOil = tbl.dlnOil;
dlnCommodity = tbl.dlnCommodity;

% Empirical SD of each shock series, computed once over the exact 132-obs
% 2009-2019 estimation sample above (same Target/Path used as regressors
% below). Exported alongside the IRFs (as 'shock_sd') so LP_Plot.R can
% rescale the raw per-1-unit responses to per-1-SD-shock responses without
% needing separate access to Consolidated.csv or risking a different sample
% window than what was actually used to estimate the LPs.
Target_SD = std(Target);
Path_SD = std(Path);

country_columns = [3 5 6];
for country_col = country_columns
    y1 = tbl(:,country_col);
    Country = name1(country_col);

    % Clear temporary variables
    % clear opts tbl
    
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
    nlag = 3;
    TSLS = false;
    
    %% Target Shock
    % -----  Exogenous Variables + Shock Variable Settings ---
    %Instrument (If 2SLS)
    z = Target;
    %Shock Variable
    x = Target;

    %Observables
    % script's lagged-control set (own lags of outcome and shock are added
    % automatically by both R's lp_wild and MATLAB's lag-of-full-system xcontrol
    % loop below).

    % m1 = fitlm([FX Shadow],table2array(y1));
    % y1 = m1.Residuals(:,'Raw');

    % ts_data = timetable(Date, table2array(y1));

    % [Trend,Cyclical] = hpfilter(ts_data);
    y = [table2array(y1)/100 Target Path FX Shadow dlnOil];
    %Exog Only for DF Calculation
    [a k] = size([Target Path]);
    %Observables Difference Indicator (0 for levels, 1 for first diff)
    %Set 0 for variables you have already kept as levels and 1 for variables
    %that are set as first differenced. R's cumulative = FALSE for this
    %regression -> no cumulation, so every column is 0 here.
    delY = [0 0 0 0 0 0];
    
    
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
    % alpha = 0.05 gives a 90% two-sided HAC confidence interval under the
    % LP_Function convention used throughout the replication package.
    alpha = 0.05;
    se_type = 1;
    
    % -----  Run The Local Projection ---
    [irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type);
    
    % -----  Capture for CSV export (R/ggplot) ---
    % Column 1 of irf_lp_est/irf_mat_L/irf_mat_U is the response of PPI.
    % Store it before the Path call overwrites the LP output matrices.
    TargetShock_est = irf_lp_est(:,1);
    TargetShock_L   = irf_mat_L(:,1);
    TargetShock_U   = irf_mat_U(:,1);
    
    %% Path Shock
    % -----  Exogenous Variables + Shock Variable Settings ---
    %Instrument (If 2SLS)
    z = Path;
    %Shock Variable
    x = Path;
    %Observables
    y = [table2array(y1)/100 Target Path FX Shadow dlnOil];
    %Exog Only for DF Calculation
    [a k] = size([Path Target]);
    %Observables Difference Indicator (0 for levels, 1 for first diff)
    delY = [0 0 0 0 0 0];
    
    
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
    
    file_name = 'LP_IRF_monthly_' + string(Country) + '.csv';
    outfile = fullfile(ProjectDir, file_name);
    writetable(export_tbl, outfile);
    fprintf('Wrote %s (%d rows) for R/ggplot plotting via PlotPPI.R.\n', outfile, height(export_tbl));
end
