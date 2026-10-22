function [betahat, se, varcov, res, fstat] = OLS(Y,X, HomSked, truncation,ikern) 
%Purpose: perfom OLS 
%Input: y: N by 1 dependent variable
%Input: x: N by K independent variables
%HomSked: homogeneous vs HAC
%constant: boolean-- true if constant, false if no constant
%truncation: Truncation parameter. Use rule of thumb
%kern: kernel type. 1 for triangular and 2 for rectangular
%Output: betahat: point estimate
%Output: varcov: VarianceCovariance Matrix
%Output: res: residuals 
%Output: XBig: X matrix 
%Output: f: fstat (only if 1st Stage) Normal t-stat for basic LP

%-------(1) Calculate Coefficients -------
[N,k] = size(Y);
Xbig = X;
t = size(Xbig,2);
XX = Xbig' * Xbig;
Xy = Xbig' * Y; 
betahat = inv(XX) * Xy;
v=zeros(size(Xbig,2),size(Xbig,2));

%-------(2) Calculate Standard Errors ------ 

if nargout > 1
    yhat = Xbig * betahat;
    u = Y - yhat;
    z = Xbig.*repmat(u,1,size(Xbig,2));
    res = kron(Xbig,ones(1,k)).*repmat(u,1,t);
    kern = zeros(truncation+1,1);
    
    for ii = 0:truncation
        kern(ii+1,1)= 1;
        if truncation >0
            if ikern ==1
                kern(ii+1,1)= (1-(ii/(truncation+1)));
            end
        end
    end
    
    if HomSked == 1
            sig = kron(inv(XX),(u'*u)/N);
            sig = N/(N-t)* sig;
        else
            for ii = -truncation:truncation
                if ii <=0
                    r1 = 1;
                    r2=size(z,1)+ii;
                else
                    r1 = 1+ii;
                    r2=size(z,1);
                end
                v = v + kern(abs(ii) + 1,1)*(z(r1:r2,:)'*z(r1-ii:r2-ii,:));
                sig = inv(XX)*v*inv(XX);
            end
    end
end
varcov = sig;
se = diag(sqrt(sig)); 
    res = u; 
fstat = (betahat(1)/se(1))^2;
return