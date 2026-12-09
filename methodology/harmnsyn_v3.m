function uout=harmnsyn_v3(a,t,n,Nharmn)
%  function uout=harmnsyn_v3(a,t,n,Nharmn)
%	Synthesize a series from a at times t.
%   JOD
%   Nov, 2005
%

if nargin==3                % use the standard periods
  omeg(1)=2*pi/(24*.518);
  omeg(2)=2*pi/(24*.527);
  omeg(3)=2*pi/(24*.5);
  omeg(4)=2*pi/(24*1.076);
  omeg(5)=2*pi/(24*0.997);
  omeg(6)=2*pi/(24*.518*.5);
  omeg(7)=2*pi/(24*.518/3);
  if n>7; a=['ERROR: N>5!'];return; end
else
  omeg=2*pi./Nharmn;                 % use the specified periods 
end

uout=a(1);
for ii=[2:2:length(a)-1]
  uout=uout+a(ii)*cos(omeg(ii/2)*t')+a(ii+1)*sin(omeg(ii/2)*t');
end
