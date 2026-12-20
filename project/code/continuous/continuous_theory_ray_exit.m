function [lambda,info]=continuous_theory_ray_exit(a,v,w)
arguments
 a (2,1) double {mustBeFinite}
 v (2,1) double {mustBeFinite}
 w (1,1) double {mustBeFinite,mustBeNonnegative}
end
sc=max([abs(a);w]);vm=max(abs(v));info=struct('BaselineRoundoffClipped',false,'ValidBaseline',true,'Scale',sc,'VectorScale',vm);
if sc==0,if vm==0,lambda=Inf;else,lambda=0;end;return;end
an=a/sc;wn=w/sc;na=hypot(an(1),an(2));c=(wn-na)*(wn+na);
tol=64*eps*max(wn^2,na^2);
if c< -tol,lambda=NaN;info.ValidBaseline=false;return;end
if c<0,c=0;info.BaselineRoundoffClipped=true;end
if vm==0,lambda=Inf;return;end
vn=v/vm;nv=hypot(vn(1),vn(2));u=vn/nv;b=an.'*u;d=sqrt(b*b+c);
if b>=0
 if c==0,distance=0;else,distance=c/(d+b);end
else,distance=d-b;end
if distance==0,lambda=0;return;end
[fr,er]=log2(distance);[fs,es]=log2(sc);[fv,ev]=log2(vm);
lambda=pow2((fr*fs)/(fv*nv),er+es-ev);
end
