
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: October 10, 2025
% Authors: Anirban Sanyal and Harrison Shieh
% Main code taken from di Giovanni and Hale (2021)
%
% Program: 
%
% This file loads in the raw data for:
%
%  - Returns and monetary shocks 
%  
%
%  - Input-output matrix 


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global ymin ymax yomit IOY I N K T nety_ols_s nety_mg_s nety_rc_s x_usd_y_miA_w_s usd_y_miA_w_s ry_miA_w_s y_miA_w_s y_mA_w_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename flag dat fn fn1
   
% Load and prep returns and shocks data for regressions

dataspatialnew = dat;
size(dataspatialnew)

%%

countryISO = dataspatialnew.countryISO;
industry_i = dataspatialnew.industry_i;

y_mi = dataspatialnew.Return;
Target = dataspatialnew.Target;
Path = dataspatialnew.Path;
date = dataspatialnew.date;
year = dataspatialnew.year;

clear dataspatialnew fn;

% Get vector of unique country codes to use for indices later

cty = unique(countryISO);

% Constrain country data to time sample

y_mi_s = y_mi(year>=ymin&year<=ymax&year~=yomit);
Target_s = Target(year>=ymin&year<=ymax&year~=yomit);
Path_s = Path(year>=ymin&year<=ymax&year~=yomit);
date_s = date(year>=ymin&year<=ymax&year~=yomit);


y_mA_w_s = y_mi_s;

T = size(unique(date_s),1);

clearvars -except fn1 flag I N K T IOY cty ymin ymax yomit *_s dir* rep savename



fn = fn1;
CCC = load(fn);

A_in = table(CCC.mat_var);
A_out_new = table2array(A_in);      % 4+3*1404 columns

if flag == 1
    disp('Sample prep for upstream effect')
    A_out_new = A_out_new(:,1:end);
else
    disp('Sample prep for downstream effect')
    A_out_new = A_out_new(:,1:end)';
end

MM_A = size(A_out_new);

for kk = 1:MM_A(1)
    A_out_new(kk,:) = A_out_new(kk,:)/sum(A_out_new(kk,:));
end



A_s = A_out_new;



clearvars -except flag I N K T IOY cty ymin ymax yomit *_s* dir* rep savename
