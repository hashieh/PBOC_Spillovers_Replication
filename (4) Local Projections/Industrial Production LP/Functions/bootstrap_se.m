function beta_lim = bootstrap_se(res,betahat,M,xp,HomSked, truncation,ikern,type,alpha)

% -------------------------------------------------------------------------
% This function is used for deriving bootstrap SE
% Use inside LP code
%
% Input:
% res: Residual from original regression
% betahat: Estimated beta from origibal regression
% M: Number of bootstrap iterations
% xp: exogeneous regressors
% (HomSked, truncation,ikern): input drawn from original regression
% type: "normal" for simple non-parametric bootstrap and "other" for Wild
% bootstrap
%
% Output:
% beta_lim: (Order Number of regressors X 2) contains upper and lower limit
% of CI of betahat based on choice of alpha
% -------------------------------------------------------------------------

    N = size(res);
    N1 = size(betahat);
    
    beta_boot = zeros(M,N1(1));
    
    for i = 1:M
        if type == "normal"
            res1 = randsample(res,N(1),true);
        else
            res1 = WildBoot(res,1);
        end

        yp = xp * betahat + res1;
        [betahat1, se, varcov, res, fstat] = OLS(yp, xp, HomSked, truncation,ikern);
        beta_boot(i,:) = betahat1;

    end
    
    beta_l = quantile(beta_boot,alpha/2);
    beta_u = quantile(beta_boot,(1-alpha/2));
    beta_lim = [beta_l;beta_u];
end