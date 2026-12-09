function [y, beta] = MYdetrend(x,t)
%DETREND Remove a linear trend from a vector, usually for FFT processing.
%   Handles NaNs1
%   Y = DETREND(X) removes the best straight-line fit linear trend from the
%   data in vector X and returns the residual in vector Y.  If X is a
%   matrix, DETREND removes the trend from each column of the matrix.
%
if nargin<2
    t=1:length(x);
end
t=t(:);x=x(:);

iuse=find(~isnan(x));
if length(iuse)>3
 % [beta,SSE,dof, invXdshX]=wmsregr(x(iuse),t(iuse));
  [beta,betaint]=regress(x(iuse),[t(iuse) ones(length(iuse),1) ]);
  beta=flipud(beta);
  xr =beta(2)*t+beta(1);
  y  =x-xr;
else
  y=x*NaN; disp('Insufficient data to detrend')
end
%figure; 
%plot(t,x,t,xr,t,y)
