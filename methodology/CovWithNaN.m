function c=CovWithNaN(x,y, t, lags)
%
%   c=CovWithNaN(x,y, t, lags)
%
%
%  Compute the lagged covariance function of x and y.
%  These may contain NaNs. 
%  The sample times (locations) are in t. These may be 
%  spaced at irregualar intervals.
%  The lags at which the covariance is required is in lags
%
%  requires nanmean and nanstd
%  Based on the LaggedSpaceCorV2.m function in MATLABTOOLS/local
%
%  JOD, July 2010
%



% Make columns and check length
[Nx,Mx]=size(x); [Ny,My]=size(y);
if (Nx>1 & Mx>1); disp('Error in x, works for vectors only'); c=NaN; return; end
if (Ny>1 & My>1); disp('Error in y, works for vectors only'); c=NaN; return; end

x=x(:);y=y(:);
Nx=length(x);Ny=length(y);
if(Nx-Ny~=0); disp('Vectors need to be same length'); c=NaN;return; end 

% check length of t
if nargin>2
 [Nt,Mt]=size(t);
 if (Nt>1 & Mt>1); disp('Error in t, works for vectors only'); c=NaN; return; end
 t=t(:);
 if(Nx-Nt~=0); disp('Error in t. need to be same length as x'); c=NaN;return; end 
else
 t=[1:Nx]';Nt=Nx;
end

% demean series and compute all possible products
xx=x-nanmean(x);
yy=y-nanmean(y);

%compute covariance matrix for all possible lags
ac=yy*xx'; 

% compute all possible lags 
t1=t*ones(1,Nt);
dt=t1-t1';

if nargin<4
  %   average the covariance at the default intervals (1) along diagonals
  ic=0;
  for nn=-Nx+1:Nx-1
   ic=ic+1;
   c(ic)=nanmean(diag(ac,nn));   cstd(ic)=nanstd(diag(ac,nn));
  end  
else
  %   average the covariances at the bins specified
  Nbin=length(lags)-1;
%  for nn=1:Nbin-1
  for nn=1:Nbin
    iuse=find( dt(:)>=lags(nn) & dt(:)<lags(nn+1));
    c(nn)=nanmean(ac(iuse));     cstd(nn)=nanstd(ac(iuse));
  end  

end

