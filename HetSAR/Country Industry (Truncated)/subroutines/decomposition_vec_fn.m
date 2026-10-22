%% decomposition_vec_fn

function [Decomp,Decomp_vec,Total,Total_vec] = decomposition_vec_fn(beta,rho,Wp)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: April 2020
% Authors: Julian di Giovanni and Galina Hale
%
% Updated: September 2026
%
% This function computes LeSage-Pace and AAK decompositions of the effect
% of each shock. The estimated heterogeneous SAR is
%
%   y = diag(rho) * Wp * y + beta * shock + error,
%
% so its reduced-form multiplier is
%
%   V = (I - diag(rho) * Wp)^(-1).
%
% For every shock, output columns are ordered consistently as
%
%   1. LeSage-Pace direct
%   2. AAK direct
%   3. LeSage-Pace indirect
%   4. AAK indirect
%
% LeSage-Pace direct is diag(V).*beta and its indirect component is the
% total effect minus that direct component. AAK direct is beta and its
% indirect component is the total effect less beta.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

n = size(Wp,1);
num_shocks = size(beta,2);

% Use the same ordering as the estimated structural equation. Solving a
% linear system is numerically preferable to explicitly calling inv().
V = (eye(n) - diag(rho)*Wp) \ eye(n);
diagV = diag(V);

Decomp = zeros(1,4,num_shocks);
Decomp_vec = zeros(n,4,num_shocks);
Total = zeros(1,num_shocks);
Total_vec = zeros(n,1,num_shocks);

for i = 1:num_shocks
    beta_i = beta(:,i);

    lp_direct_vec = diagV.*beta_i;
    total_vec_i = V*beta_i;
    lp_indirect_vec = total_vec_i - lp_direct_vec;

    aak_direct_vec = beta_i;
    aak_indirect_vec = total_vec_i - aak_direct_vec;

    Decomp_vec(:,1,i) = lp_direct_vec;
    Decomp_vec(:,2,i) = aak_direct_vec;
    Decomp_vec(:,3,i) = lp_indirect_vec;
    Decomp_vec(:,4,i) = aak_indirect_vec;

    Decomp(1,:,i) = mean(Decomp_vec(:,:,i),1);
    Total(1,i) = mean(total_vec_i);
    Total_vec(:,1,i) = total_vec_i;

end

end
