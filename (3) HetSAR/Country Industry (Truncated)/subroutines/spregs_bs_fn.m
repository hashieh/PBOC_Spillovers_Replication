%% spregs_bs_fn.m

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: April 2020 - May 25, 2020
% Authors: Julian di Giovanni and Galina Hale
%
% Function: 
%
% This files runs the heterogeneous panel SAR collects the beta to create 
% the standard deviation and bias of the point estimates. Further, we also
% also collect terms and stand deviations for the decompositions.
% Will create the matrices results to take into account multiple possible 
% exogenoous variables (shocks). Columns will be K wide to take this 
% into account.
% For wild bootstrap reference, see https://www.math.kth.se/matstat/gru/sf2930/papers/wild.bootstrap.pdf
% equation (12) - continuous Mammen(1993)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [BETA,RHO,DEC,DECINT,DECUSA,mbeta,mrho,mbeta_int,mbeta_usa,mrho_int,mrho_usa,DIECT_RATIO] = spregs_bs_fn(rhs0,eps0,Nrep,shock_mat0,beta0,rho0,beta_int0,beta_usa0,rho_int0,rho_usa0,W,BootstrapType)

global ymin ymax yomit IOY I N K T y_mi_s y_m_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename

% This function uses spregs_run_fn to run a bootstrap loop
% will add the decomposition part later - once this works - just adding
% more output  

B = Nrep;  % number of bootstrap iterations
[NJ,T]=size(eps0);  %make a change for N countries - this is J and T

% This replication uses the original observation-level wild bootstrap:
% every country-industry-month cell receives an independent Mammen draw.
% Retain BootstrapType in the function signature for call compatibility,
% but do not permit a monthly-clustered fallback.
if nargin < 12 || isempty(BootstrapType)
   BootstrapType = 'ObservationLevel';
end

if ~strcmp(BootstrapType,'ObservationLevel')
   error('This replication requires the original ObservationLevel bootstrap.')
end

% FF == 0 for wild bootstrap and FF == 1 for non-parametric bootstrap
FF = 0;

if K == 1
   BETA = zeros(NJ,B);
   RHO = zeros(NJ,B);
   BETAn = zeros(NJ,B);
   RHOn = zeros(NJ,B);
   Yboot = zeros(NJ,T,B);
   mbeta = zeros(B,K);
   mbeta_int = zeros(B,K);
   mbeta_usa = zeros(B,K);
   mrho = zeros(B,K);
   mrho_int = zeros(B,K);
   mrho_usa = zeros(B,K);
   DEC = zeros(4,B);
   DECINT = zeros(4,B);
   DECUSA = zeros(4,B);
   DECV1 = zeros(NJ,B);
   DECV2 = zeros(NJ,B);
   DECV3 = zeros(NJ,B);
   DECV4 = zeros(NJ,B);
else
   BETA = zeros(NJ,B,K);
   RHO = zeros(NJ,B);
   BETAn = zeros(NJ,B,K);
   RHOn = zeros(NJ,B);
   Yboot = zeros(NJ,T,B);
   mbeta = zeros(B,K);
   mbeta_int = zeros(B,K);
   mbeta_usa = zeros(B,K);
   mrho = zeros(B,1);
   mrho_int = zeros(B,1);
   mrho_usa = zeros(B,1);
   DEC = zeros(4,B,K);
   DECINT = zeros(4,B,K);
   DECUSA = zeros(4,B,K);
   DECV1 = zeros(NJ,B,K);
   DECV2 = zeros(NJ,B,K);
   DECV3 = zeros(NJ,B,K);
   DECV4 = zeros(NJ,B,K);
end
DIECT_RATIO = zeros(B,2,K);
obs=NJ*T;
eps=eps0*sqrt(obs/(obs-NJ));
rng('default');

progress_step = max(1,ceil(B/20));
fprintf('Starting %s wild bootstrap: 0 of %d completed\n',BootstrapType,B)

for b = 1:B
    bb = b;
    rng(bb);  % this sets the seed =b
    if FF == 0
    % Continuous Mammen (1993) perturbations.
        %eps=eps0*sqrt(obs/(obs-NJ));
        eps = eps0;
        % Independent perturbation for every country-industry-month cell.
        uuu = normrnd(0,1,[1,NJ * T]);
        vvv = normrnd(0,1,[1,NJ * T]);
        Dd = uuu/sqrt(2) + 0.5*(vvv.*vvv-ones(1,NJ * T));
        DD = reshape(Dd,NJ,T);
        y_mat_boot = rhs0 +  DD.*eps;
    else
        eps = randsample(reshape(eps0,1,[]),NJ*T,true);
        eps = reshape(eps,NJ,T);
        y_mat_boot = rhs0 + eps;
    end
    
    % get unbiased if no disturbance...
    Yboot(:,:,b)=y_mat_boot;
    [~,~,dec,dec_vec,dec_int,dec_usa,~,~,eps,~,beta,rho,~,~,beta_int,beta_usa,rho_int,rho_usa] = spregs_run_fn(W,y_mat_boot,shock_mat0);
    if K == 1
       BETA(:,b) = beta;
       RHO(:,b) = rho;
       BETAn(:,b) = beta - beta0;
       RHOn(:,b) = rho - rho0;
       DEC(:,b)=dec(:);
       DECINT(:,b)=dec_int(:);
       DECUSA(:,b)=dec_usa(:);
       DECV1(:,b) = dec_vec(:,1);
       DECV2(:,b) = dec_vec(:,2);
       DECV3(:,b) = dec_vec(:,3);
       DECV4(:,b) = dec_vec(:,4);
       mbeta(b) = mean(beta) - mean(beta0);
       mbeta_int(b) = mean(beta_int) - mean(beta_int0);
       mbeta_usa(b) = mean(beta_usa) - mean(beta_usa0);
       mrho(b) = mean(rho) - mean(rho0);
       mrho_int(b) = mean(rho_int) - mean(rho_int0);
       mrho_usa(b) = mean(rho_usa) - mean(rho_usa0);
       DIECT_RATIO(b,1,1) = abs(DEC(1,b))/(abs(DEC(1,b)) + abs(DEC(3,b)));
       DIECT_RATIO(b,2,1) = abs(DEC(2,b))/(abs(DEC(2,b)) + abs(DEC(4,b)));
    else
       for i = 1:K
       	  BETA(:,b,i) = beta(:,i);
          BETAn(:,b,i) = beta(:,i) - beta0(:,i);
          DEC(:,b,i) = reshape(dec(1,:,i),4,1);
          DECINT(:,b,i)=reshape(dec_int(1,:,i),4,1);
          DECUSA(:,b,i)=reshape(dec_usa(1,:,i),4,1);
          DECV1(:,b,i) = dec_vec(:,1,i);
          DECV2(:,b,i) = dec_vec(:,2,i);
          DECV3(:,b,i) = dec_vec(:,3,i);
          DECV4(:,b,i) = dec_vec(:,4,i);
          mbeta(b,i) = mean(beta(:,i)) - mean(beta0(:,i));
          mbeta_int(b,i) = mean(beta_int(:,i)) - mean(beta_int0(:,i));
          mbeta_usa(b,i) = mean(beta_usa(:,i)) - mean(beta_usa0(:,i));
          DIECT_RATIO(b,1,i) = abs(DEC(1,b,i))/(abs(DEC(1,b,i)) + abs(DEC(3,b,i)));
          DIECT_RATIO(b,2,i) = abs(DEC(2,b,i))/(abs(DEC(2,b,i)) + abs(DEC(4,b,i)));
       end
       RHO(:,b) = rho;
       RHOn(:,b) = rho - rho0;
       mrho(b) = mean(rho) - mean(rho0);
       mrho_int(b) = mean(rho_int) - mean(rho_int0);
       mrho_usa(b) = mean(rho_usa) - mean(rho_usa0);
    end

    if b == 1 || mod(b,progress_step) == 0 || b == B
        fprintf('Bootstrap progress: %d of %d completed (%0.0f%%)\n', ...
                b,B,100*b/B)
    end
end
