function [betahat, varcov, se, res] = TSLP(Y,X,Z, HomSked, constant, truncation, ikern) 
%Purpose: perfom 2SLS
%Input: y: N by 1 dependent variable
%Input: x: N by K independent variables
%Input: z: N by K instruments 
%HomSked: homogeneous vs HAC
%constant: boolean-- true if constant, false if no constant
%truncation: Truncation parameter. Use rule of thumb. Set outside function
%kern: kernel type. 1 for triangular and 2 for rectangular
%Output: betahat: point estimate
%Output: varcov: VarianceCovariance Matrix
%Output: res: residuals 
%Output: XBig: X matrix 

%-------(1) Calculate Coefficients  -------
[N,k] = size(Y);
Xbig = [X ones(N,constant)];
t = size(Xbig,2); 
zhat = Z*inv(Z'*Z)*Z'*Xbig; 
ZZ = zhat'*zhat;
betahat = inv(ZZ)*zhat'*Y;

%-------(2) Calculate SE  -------

u = Y - Xbig*betahat;
w = zhat.*repmat(u,1,size(Xbig,2));
v = zeros(size(Xbig,2), size(Xbig,2));

%Form kernel
kern = zeros(truncation+1,1);

for ii = 0:truncation
    kern(ii+1,1)= 1;
    if truncation > 0
        if ikern ==1
            kern(ii+1,1) = (1-(ii/(truncation+1)));
        end
    end
end

%Homoskedastic Errors
if HomSked == 1
        sig = kron(inv(ZZ),(u'*u)/N);
        sig = N/(N-t)*sig;
    else
        %HAC Errors
        for ii = -truncation:truncation
            if ii <=0
                r1=1;
                r2=size(w,1)+ii;
            else
                r1=1+ii;
                r2=size(w,1);
            end
            v = v+kern(abs(ii)+1,1)*(w(r1:r2,:)'*w(r1-ii:r2-ii,:));
            sig = inv(ZZ)*v*inv(ZZ);
        end
end

varcov = sig;
se = diag(sqrt(sig));
res = u;
return 