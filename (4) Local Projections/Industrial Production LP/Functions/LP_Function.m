function [irf_lp_est,irf_lp_se, irf_lp_smpl,irf_mat_L,irf_mat_U] = LP_Function(calvec, y, delY, TSLS, HomSked, constant, truncation, ikern, h, xreg, zreg,M,type,alpha,se_type) 

% -----------------------------------------------------------------------------------------
% Local projection code.
%
% Input variables:
% M: Number of bootstrap iteration
% type: "normal" for non-parametric bootstrap and any value for
% Wildbootstrap
% alpha: Tail probability for parametric confidence intervals (0.05 gives a nominal 90% interval);
%        total tail probability for bootstrap confidence intervals.
% se_type: = 1 for Exact SE estimates; = 2 for bootstrap SE
%
% Output of the function:
% irf_lp_est:
% irf_lp_se:
% irf_lp_smpl:
% -----------------------------------------------------------------------------------------

if nargout > 1
  nr = size(xreg,2);
  irf_mat = NaN(h+1,size(y,2));    % Matrix for storing IRFS
  irf_mat_se = NaN(h+1,size(y,2)); % IRF Standard errors (from HAC)
  irf_mat_L = NaN(h+1,size(y,2)); % IRF Lower CI
  irf_mat_U = NaN(h+1,size(y,2)); % IRF Upper CI
  irf_mat_smpl = NaN(h+1,2);           % First and Last observation in Sample

    %Two Stage LP
    if se_type == 1
        disp('CI Type = Parametric')
    else
        disp('CI Type = Bootstrap')
        if type == "normal"
            disp('Non-parametric bootstrap')
        else
            disp('Wild bootstrap')
        end
    end


    if TSLS == 1
            for iseries = 1:size(y,2)
                for ilead = 0:h
                    if delY(iseries) == 0
                        yreg = lag(y(:,iseries),-ilead);
                    elseif delY(iseries) == 1
                        yreg = y(:,iseries);
                        for j = 1:ilead
                            yreg = yreg+lag(y(:,iseries),-j);
                        end
                    end
                    tmp = packr([yreg xreg zreg calvec]);
                    yp = tmp(:,1);
                    xp = tmp(:,2:nr+1);
                    zp = tmp(:,nr+2:end-1);
                    cp = tmp(:,end);
                    [betahat, varcov, se, res] = TSLP(yp, xp, zp, HomSked, constant, truncation, ikern);
                    irf_mat(ilead+1,iseries) = betahat(1);
                    irf_mat_se(ilead+1,iseries) = se(1);
                        if iseries == 1
                           irf_mat_smpl(ilead+1,1) = cp(1);
                           irf_mat_smpl(ilead+1,2) = cp(end);
                        end
                end
            end
       %Simple LP
    else 
          for iseries = 1:size(y,2)
                for ilead = 0:h
                    if delY(iseries) == 0
                        yreg = lag(y(:,iseries),-ilead);
                    elseif delY(iseries) == 1
                        yreg = y(:,iseries);
                        for j = 1:ilead;
                            yreg = yreg+lag(y(:,iseries),-j);
                        end
                    end
                    tmp = packr([yreg xreg calvec]);
                    yp = tmp(:,1);
                    xp = tmp(:,2:nr+1);
                    cp = tmp(:,end);
                    [betahat, se, varcov, res, fstat] = OLS(yp, xp, HomSked, truncation,ikern);
                    beta_lim = bootstrap_se(res,betahat,M,xp,HomSked, truncation,ikern,type,alpha);

                    if se_type == 1
                        k = size(betahat);
                        dnobs = size(res);
                        df = dnobs(1) - k(1) - 1;
                        tcrit = tinv(alpha, df);
    
                        upper = betahat(1) + (tcrit*se(1));
                        lower = betahat(1) - (tcrit*se(1));
                    else
                        upper = beta_lim(2,1);
                        lower = beta_lim(1,1);
                    end

                    irf_mat(ilead+1,iseries) = betahat(1);
                    irf_mat_se(ilead+1,iseries) = se(1);
                    irf_mat_L(ilead+1,iseries) = upper;
                    irf_mat_U(ilead+1,iseries) = lower;

                        if iseries == 1
                           irf_mat_smpl(ilead+1,1) = cp(1);
                           irf_mat_smpl(ilead+1,2) = cp(end);
                        end
                end
          end
      
    end
end 
irf_lp_est = irf_mat;
irf_lp_se = irf_mat_se;
irf_lp_smpl = irf_mat_smpl;
irf_mat_L = irf_mat_L;
irf_mat_U = irf_mat_U;
return 
