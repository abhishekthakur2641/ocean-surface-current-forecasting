function [ a, err,uout]=harmn_v4(uin,tin,n,periods)
%
%  function [ a, err,uout]=harmn_v4(uin,tin,n,periods)
%
%  harmn_v4(); runs a demo
%
%  harmn_v2 March, 2001 is a revision of 
%	 harmn		9:11PM  6/7/95.
%
%	This script estimates n harmonics and
%	a const.  Uses  M2, N2, S2, O1, K1, M4, M6 and mean
%  UNLESS there is a periods array specified,
%  then the periods (hours) are used.
%
%  V3 tolerates NaNs
%  V4 Doesn't fit the mean but computes it first.
%                       March 2005
%
%test code
if nargin==0; omeg=2*pi/12.42;
t=0:.25:5*12.42;uin=.0005*t.^2+t/1200.42+10.1*cos(omeg*t);
tin=t;n=1;
end

if nargin<4 
    %https://tidesandcurrents.noaa.gov/publications/Tidal_Analysis_and_Predictions.pdf
Thrs=[12.4206  12.6583  12 25.8193  23.9345  6.2103 4.1402];
% M2, N2, S2, O1, K1, M4, M6
%  omeg(1)=2*pi/(24*.518);  % These seem to be errors (dec 2025)
%  omeg(2)=2*pi/(24*.527);
%  omeg(3)=2*pi/(24*.5);
%  omeg(4)=2*pi/(24*1.076);
%  omeg(5)=2*pi/(24*0.997);
%  omeg(6)=2*pi/(24*.518*.5);
%  omeg(7)=2*pi/(24*.518/3);
 omeg=2*pi./Thrs;
  if n>7; a=['ERROR: N>6!'];return; end

else  
   omeg=2*pi./periods   ;
   n=length(omeg);
end   

% make sure the vectors are rows;
tin=tin(:)';uin=uin(:)';

iuse=find(~isnan(uin) & ~isnan(tin));
t=tin(iuse);
u=uin(iuse);

umn=mean(u); %%% there are no nans here.
uu=u-umn;    %%% De-mean the series

for nn=1:n                %%% changed these to avoid mean 
 A(:,2*nn-1)  =    cos(omeg(nn)*t');
 A(:,2*nn)    =    sin(omeg(nn)*t');
end

alph=A'*A;
beta=A'*uu';
a=alph\beta;
err=inv(alph);
uout=umn;
for ii=[2:2:2*n]
  uout=uout+a(ii-1)*cos(omeg(ii/2)*tin')+a(ii)*sin(omeg(ii/2)*tin');
end

a=[umn; a];

if nargin==0;
    figure; plot(tin,uin, tin,uout)
end