%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [x,P,beta]=GMforecast(y,r,rg,SRyUse,lags,Noise,detrend,ploton )
%
%
lrg=length(rg);
% eliminate NaNs
iuse=(find(~isnan(y)));

%extract and detrend data to be used
% extend the trend and mean to the forecast
% times

if strcmp(detrend(1:4),'line')
 [dbinDOcdtrnd,beta]=MYdetrend(y(iuse),r(iuse));
else
 beta(1)=nanmean(y(iuse)');
 beta(2)=0;
 dbinDOcdtrnd=y(iuse)'-beta(1);
end

if nargin>7
figure; plot(r(iuse),y(iuse),'b',...
             r(iuse),beta(1)+beta(2)*r(iuse),'r',...
             rg,beta(1)+beta(2)*rg,'r--',...
             r(iuse),dbinDOcdtrnd,'g',...
             rg,ones(size(rg)),'m+')
end
%         
% Construct the covariances where needed
%
r1 = repmat(rg',[1 length(r(iuse))]);
r2 = repmat(r(iuse),[1 length(rg)]);         
rlag=r1-r2';
Rmd=interp1(lags,SRyUse,rlag(:),'spline');   
Rmd=reshape(Rmd,lrg,length(iuse));

r2 = repmat(r(iuse),[1 length(iuse)]);         
rlag=r2-r2';
Rdd0=interp1(lags,SRyUse,rlag(:),'spline');   
Rdd0=reshape(Rdd0,length(iuse),length(iuse));

Rdd = Rdd0 + Noise*eye(size(Rdd0));

%Compute GM at all grid required
x =  Rmd*(Rdd\(dbinDOcdtrnd(:)));
xtrd=beta(1)+beta(2)*rg';

% Compute expected square errors
ssq=Rdd(1,1);
P = ssq-diag(Rmd*inv(Rdd)*Rmd');
if nargin>7
 plot(r(iuse),y(iuse),'b+',...
      rg,x+xtrd,'bo'); hold on
  errorplt(rg,x+xtrd,sqrt(P),'r');
end
x=x+xtrd;

