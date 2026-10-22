%% spregs_run_fn.m

function [results,results_eye,decomp,decomp_vec,decomp_int,decomp_usa,total,total_vec,eps,a_x,beta,rho,consta,rhs,beta_int,beta_usa,rho_int,rho_usa,beta_se,rho_se,Indirecteffect_se,directeffect_se] = spregs_run_fn(W,y_mat,shock_mat,UseMultiStart)

% y_mat = y_mat0;
% shock_mat = shock_mat0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Date: April 2020
% Authors: Julian di Giovanni and Galina Hale
% Galina added beta_int/usa and rho_int/usa May 25, 2020
%
% Function: 
%
% This files runs the heterogeneous panel SAR. It further performs two
% decompositions of the total effect between direct and indirect effects,
% both for all countries but for international and USA separately. It also
% creates the Residuals needed for the bootstrapping methodology.
%
% Auxilary files uses:
%
%  - fn_ml_Npsi_NKbeta_Nsgmsq.m: Acquaro et al. MLE function
%  - decomposition_vec_fn.m: decomposition function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  

global ymin ymax yomit IOY I N K T y_mi_s y_m_s A_s alpha_s m_eps csR_cty ...
   year_s TAU_s dir_returns dir_wiod dir_mat dir_output rep savename 

if nargin < 4
    UseMultiStart = false;
end

%% Regressions

% Constant and shock

ssh = size(shock_mat,3);

a_x = ones(size(W,1),T,(1+ssh));
a_x(:, :, 2:end) = shock_mat; 
% a_x(:,:, 1) = repmat(yearvec,1,size(W,1))';   % this line adds annual trend
if UseMultiStart
    RandomSeed = 1234;
    NumberRandomStarts = 10;
    RandomJitterScale = 0.10;
    PreviousRandomState = rng;
    RandomStateCleanup = onCleanup(@() rng(PreviousRandomState));
    rng(RandomSeed,'twister')

    NumberStarts = NumberRandomStarts + 1;
    CandidateResults = cell(NumberStarts,1);
    StartType = strings(NumberStarts,1);
    StartType(1) = "Default";
    CandidateResults{1} = fn_ml_Npsi_NKbeta_Nsgmsq(y_mat,a_x,W);

    NumberUnits = size(W,1);
    NumberRegressors = size(a_x,3);
    for StartIndex = 1:NumberRandomStarts
        RhoStart = max(min(RandomJitterScale*randn(NumberUnits,1),0.90),-0.90);
        BetaStart = RandomJitterScale*randn(NumberRegressors*NumberUnits,1);
        SigmaSqStart = exp(RandomJitterScale*randn(NumberUnits,1));
        InitialValues = [RhoStart;BetaStart;SigmaSqStart];
        StartType(StartIndex+1) = "SeededRandom";
        CandidateResults{StartIndex+1} = fn_ml_Npsi_NKbeta_Nsgmsq( ...
            y_mat,a_x,W,InitialValues);
    end

    Objective = cellfun(@(Candidate) Candidate.fval,CandidateResults);
    AverageRho = cellfun(@(Candidate) mean(Candidate.m_theta(:,1)),CandidateResults);
    ExitFlag = cellfun(@(Candidate) Candidate.exitflag,CandidateResults);
    Iterations = cellfun(@(Candidate) Candidate.output.iterations,CandidateResults);
    FunctionCount = cellfun(@(Candidate) Candidate.output.funcCount,CandidateResults);
    FirstOrderOptimality = cellfun(@(Candidate) Candidate.output.firstorderopt,CandidateResults);
    GradientInfinityNorm = cellfun(@(Candidate) Candidate.gradient_norm,CandidateResults);
    [~,BestStartIndex] = min(Objective);
    results = CandidateResults{BestStartIndex};
    results.multistart = table((0:NumberRandomStarts)',StartType,AverageRho,Objective, ...
        ExitFlag,Iterations,FunctionCount,FirstOrderOptimality,GradientInfinityNorm, ...
        'VariableNames',{'StartID','StartType','AverageRho','Objective','ExitFlag', ...
        'Iterations','FunctionCount','FirstOrderOptimality','GradientInfinityNorm'});
    results.multistart.Selected = (1:NumberStarts)' == BestStartIndex;
    results.multistart_seed = RandomSeed;
    results.multistart_selected = BestStartIndex - 1;
    results.multistart_number_random_starts = NumberRandomStarts;
    fprintf('Multistart selected start %d: average rho = %.6f, objective = %.6f\n', ...
        BestStartIndex-1,AverageRho(BestStartIndex),Objective(BestStartIndex))
    clear RandomStateCleanup
else
    results = fn_ml_Npsi_NKbeta_Nsgmsq(y_mat,a_x,W);
end

% Constant and shock with Identity matrix for weighting

results_eye = fn_ml_Npsi_NKbeta_Nsgmsq(y_mat, a_x, eye(size(W,1)));

%% Decomposition

beta = results.m_theta(:,3:end-1);   
rho = results.m_theta(:,1);
consta = results.m_theta(:,2);
sigmasq = results.m_theta(:,end);

[decomp,decomp_vec,total,total_vec] = decomposition_vec_fn(beta,rho,W);

% Asymptotic inference is intentionally disabled in mainresults.m. Preserve
% these outputs as empty values for compatibility with the function's
% existing output signature; inference is obtained from the wild bootstrap.
beta_se = [];
rho_se = [];
Indirecteffect_se = [];
directeffect_se = [];

% Tells us what is the index to take average of all country-sectors but USA
% (In JK07 recty=619), N is last country (USA)

recty = size(W,2) -  sum(csR_cty==N) - 1;         
rho_int = mean(rho(1:recty));
rho_usa = mean(rho(recty+1:end));
if K == 1
   decomp_int = mean(decomp_vec(1:recty,:),1);
   decomp_usa = mean(decomp_vec(recty+1:end,:),1);
   beta_int = mean(beta(1:recty));
   beta_usa = mean(beta(recty+1:end));
else
   for i = 1:K
      decomp_int(:,:,i) = mean(decomp_vec(1:recty,:,i),1);
      decomp_usa(:,:,i) = mean(decomp_vec(recty+1:end,:,i),1);
      beta_int(i) = mean(beta(1:recty,i));
      beta_usa(i) = mean(beta(recty+1:end,i));
   end
end

%% Residuals 

a_x_nc = a_x(:,:,2:end);

if K == 1
   ba = beta.*a_x_nc;
else
   ba = zeros(size(y_mat,1),size(y_mat,2));
   for i = 1:K
      r = beta(:,i).*a_x_nc(:,:,i);
      ba = ba + r;
      clear r
   end
end
rhs = (rho.*(W*y_mat)) + consta + ba;
eps = y_mat - rhs;
