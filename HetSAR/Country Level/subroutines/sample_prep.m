
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: October 10, 2025
% Authors: Anirban Sanyal and Harrison Shieh
% Main code taken from Jiovanni and Hale (2021)
%
% Program: 
%
% This file loads in the raw data for:
%
%  - Returns, monetary shocks, and macro data, which have already been
%    saved in a MAT file in an easy to use format (table)
%  
%    Filename: data_spatial_16.mat  
%
%  - Input-output matrix based on sahre of intermediates for weighting
%    matrix
%
%    - Filename: A_IC.mat
%
%  - Input-output matrix based on gross output to extract labor shares
%
%    - Filename: A_GO.mat  
%
%  - Bilateral country-pair-sector trade costs for weighting matrix.
%    Besides constarining to country-sector-year sample, will winsorize
%    to 99th percentile to kill outliers from original construction.
%
%    - Filename: TAU_sec.mat  
%    
%
% All sample variables and matrices will be saved with _s concatenated to
% end of respective original variable/matrix name.
%
%  MODIFIED: Feb 2021, import annualized data. Extracted data for sample
%  period as well. Variables have an "A" attached to them. "_w" means
%  winsorized at [p1 p99]
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global ymin ymax yomit IOY I N K T nety_ols_s nety_mg_s nety_rc_s x_usd_y_miA_w_s usd_y_miA_w_s ry_miA_w_s y_miA_w_s y_mA_w_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename flag dat fn fn1
   
% Load and prep returns and shocks data for regressions

% fn = strcat(dir_returns,'CountryIndustryReturns_Balanced.csv');
dataspatialnew = dat;
size(dataspatialnew)

%%

countryISO = dataspatialnew.countryISO;
industry_i = dataspatialnew.industry_i;
%code_i = dataspatialnew.code_i;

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

%beta = regress(y_mi_s,VIX_s);
%residual_est = y_mi_s - beta * VIX_s;
%y_mi_s = residual_est;

y_mA_w_s = y_mi_s;

T = size(unique(date_s),1);

clearvars -except fn1 flag I N K T IOY cty ymin ymax yomit *_s dir* rep savename

% IO: will use domestic and bilateral parts of the matrix for weighting

%only touch A_IC and match with root file

% fn = strcat(dir_returns,'A_IC_AVG_UPSTREAM');
% fn = strcat(dir_returns,'A_GO');
fn = fn1;
CCC = load(fn);
% A:   5:1408
% A0:  1409:2812
% A02: 2813:4216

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


%cty_code =  table2array(A_out_new(:,1));
%code_i =  table2array(A_out_new(:,2));
%year = table2array(A_out_new(:,3));

A_s = A_out_new;

% Adjust for fact we have returns data past 2014, last year of IO and TAU

% if ymax>2014
%    ymax1 = 2014;
% else
%    ymax1 = ymax;
% end
% 
% % Pull out year we want to use or use average
% % and transpose it for upstream
% 
% if IOY>ymax1
%    minY = ymin;
%    maxY = ymax1;
%    % Calculate span of country*sector to reshape
% 
%    num_sec = size(unique(code_i),1);
%    num_cty = size(unique(cty_code),1);
% 
%    A_s = zeros(num_sec*num_cty,num_sec*num_cty);
% 
%    for i = minY:maxY
%       io = (A(year==i,:));
%       A_s = io+A_s;
%    end
%    A_s = A_s/(maxY-minY+1);
% else
%    A_s = A(year==IOY,:);
% end
% clear fn
% 
% % Input shares: based on IO_out
% 
% fn = strcat(dir_returns,'A_GO');
% load(fn)
% % A:   5:1408
% % A0:  1409:2812
% % A02: 2813:4216
% 
% A_out_new = matextract_fn(A_out);  
% alpha = A_out_new;
% 
% % Pull out year we want to use or use average
% 
% if IOY>ymax1
%    minY = ymin;
%    if ymax1>2014
%       maxY = 2014;
%    else
%       maxY = ymax1;
%    end
%    % Calculate span of country*sector to reshape
% 
%    num_sec = size(unique(code_i),1);
%    num_cty = size(unique(cty_code),1);
% 
%    alpha_s = zeros(num_sec*num_cty,1);
%    for i = minY:maxY
%       a = alpha(year==i,:);
%       alpha_s = a+alpha_s;
%    end
%    alpha_s = alpha_s/(maxY-minY+1);
% else
%    alpha_s = alpha(year==IOY,:);
% end
% clear fn

% TAU: Trade costs at sector level   
% Rows: suppliers, Columns: customers

% fn = strcat(dir_returns,'TAU_sec');
% load(fn)
% TAU_new = tausec_extract_fn(TAU_sec);  % 2+44 columns
% TAU_ini = TAU_new.TAU;
% 
% % Winsorize at 99 perctile for TAU to get convergence of spatial model
% 
% TAU_res = reshape(TAU_ini,size(TAU_ini,1)*size(TAU_ini,2),1);
% TAU_res(TAU_res>prctile(TAU_res,99)) = prctile(TAU_res,99);
% 
% TAU = reshape(TAU_res,size(TAU_ini,1),size(TAU_ini,2));
% 
% % Repeat TAU across sectors within a importing country
% 
% TAU_expand = [];
% for i = 1:26
%    TAU_expand = [TAU_expand repmat(TAU(:,i),1,54)];
% end
% 
% % Pull out year we want to use or use average
% 
% if IOY>ymax1
%    minY = ymin;
%    maxY = ymax1;
%    % Calculate span of country*sector to reshape
% 
%    num_sec = size(unique(code_i),1);
%    num_cty = size(unique(cty_code),1);
% 
%    TAU_s = zeros(num_sec*num_cty,1);
%    for i = minY:maxY
%       t = TAU_expand(year==i,:);
%       TAU_s = t+TAU_s;
%    end
%    TAU_s = TAU_s/(maxY-minY+1);
% else
%    TAU_s = TAU_expand(year==IOY,:);
% end
% clear fn


clearvars -except flag I N K T IOY cty ymin ymax yomit *_s* dir* rep savename
