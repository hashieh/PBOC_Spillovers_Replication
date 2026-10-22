%% spregs_prep_fn.m

function [W,y_mat,shock_mat,y_vec,shock_vec,csR_sec,csR_cty] = spregs_prep_fn(shock)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: April 2020
% Authors: Julian di Giovanni and Galina Hale
%
% Function: 
%
% This file prepares data for spatial regressions:
%
%  - Reads in a matrix or of shocks, where the MP shocks is always the 
%    first column if there are multiple shocks.
%
%  - Define the weighting matrix to either define include TAU or not: 0/1
%    dummy in the sector term of functino (dum_tauW).
%
%  - Cleans returns, shocks and IO + TAU matrices to avoid collinearity in
%    the weighting matrix.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global ymin ymax yomit IOY I N K T y_mi_s x_usd_y_miA_w_s usd_y_miA_w_s y_mA_w_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename  IO_aut3 IO_aut2

%% Define weighting matrix before cleaning and normalization

% Note: no need to tranpose IO (A_s) to get a_ji, since supplier is column 
% vector and we use row vector. Similarly TAU doesn't need to be transposed
% either.

% if tau_W == 0
%    W = A_s*diag(alpha_s);
% else
%    W = (A_s.*TAU_s)*diag(alpha_s);
% end


 W = A_s;
 %W_aut2 = IO_aut2;
 %W_aut3 = IO_aut3;
%% Deal with missing values in returns data

% Create matrices for regressions and eliminate missing values for
% industries -- will collect row indices to extract from W matrix as well
% and create couple of vectors to keep track of which sectors (countries
% are dropped)

% for T7 change here %
y_mat = (reshape(y_mi_s,T,N*I))';
%
yM_mat = (reshape(y_mA_w_s,T,N*I))';
q = sum(y_mat,2);
idx = isnan(q);
csR_sec = repmat((1:I)',N,1);
csR_cty = zeros(size(csR_sec,1),1);
for i = 1:N
    s = I*(i-1)+1;
    e = I*i;
    csR_cty(s:e)=i;
end
y_mat(idx==1,:)=[];
csR_sec(idx==1,:)=[];
csR_cty(idx==1,:)=[];

tot_nan = sum(idx);
disp(sprintf('There are %d sectors with missing returns.',tot_nan))

% Create matrices of monetary policy shocks and other possible shocks given 
% NaN sectors that are removed using a counter from previous line

if K == 1
   shock_mat = repmat(shock',N*I-tot_nan,1);
else
   for i = 1:K
      shock_mat(:,:,i) = repmat(shock(:,i)',N*I-tot_nan,1);
   end
end

clearvars -EXCEPT *_vec *_mat I N K IOY T *_s idx tot_nan shock_n csR_sec csR_cty W dir*

% Get rid of zero neighbors for a given weighting matrix, after first 
% cleaning for  NaN occurrences in returns 

W(idx==1,:) = [];
W(:,idx'==1) =[];

% Kill zeros by rows

v_row_sum = sum(W,2);
N_without = sum(v_row_sum == 0);

if N_without > 0
    disp(sprintf('This weight matrix W has %d units without neighbours.', N_without))
    
    % locate units without neighbours
    
    v_ind_without = find(v_row_sum == 0);
    
    % locate units with neighbours
    
    v_ind_with = find(sum(W,2) ~= 0);
    m_W_temp = W(v_ind_with, v_ind_with);
    W = m_W_temp;
        
    % remove units without neighbours
    
    y_mat(v_ind_without, :) = [];
    shock_mat(v_ind_without, :, :) = [];
    csR_sec(v_ind_without, :) = [];
    csR_cty(v_ind_without, :) = [];
end

% Create vectors of shocks and returns given cleaning
    
y_vec = reshape(y_mat',size(y_mat,1)*size(y_mat,2),1);

if K == 1
   shock_vec = reshape(shock_mat',size(shock_mat,1)*size(shock_mat,2),1);
else
   shock_vec = [];
   for i = 1:K
      shv = reshape(shock_mat(:,:,i)',size(shock_mat(:,:,i),1)*size(shock_mat(:,:,i),2),1);
      shock_vec = [shock_vec shv];
      clear shv
   end
end

%% Renormalize weighting matrix so row sum is 1

W = W./repmat(sum(W,2),1,size(W,2));

[N_fin, T_fin] = size(y_mat);
disp(sprintf('(N, T) = (%d, %d)', N_fin, T_fin))

