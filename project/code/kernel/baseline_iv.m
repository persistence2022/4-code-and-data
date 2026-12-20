function c=baseline_iv(op,a,b)
if nargin<3,b=[];end
if strcmp(op,'point'),c=struct('lo',double(a),'hi',double(a));return;end
if strcmp(op,'up'),c=nextup(a);return;end
if strcmp(op,'down'),c=-nextup(-a);return;end
if ~isstruct(a),a=baseline_iv('point',a);end
if ~isempty(b)&&~isstruct(b),b=baseline_iv('point',b);end
switch op
 case 'add',lo=a.lo+b.lo;hi=a.hi+b.hi;
 case 'sub',lo=a.lo-b.hi;hi=a.hi-b.lo;
 case 'neg',c=struct('lo',-a.hi,'hi',-a.lo);return
 case 'mul'
  v=cat(3,a.lo.*b.lo,a.lo.*b.hi,a.hi.*b.lo,a.hi.*b.hi);
  lo=min(v,[],3);hi=max(v,[],3);
 case 'div'
  assert(all(b.lo>0|b.hi<0,'all'),'baseline:division','Denominator contains zero.');
  r=struct('lo',-nextup(-1./b.hi),'hi',nextup(1./b.lo));
  c=baseline_iv('mul',a,r);return
 case 'square'
  lo=min(a.lo.^2,a.hi.^2);hi=max(a.lo.^2,a.hi.^2);
  lo(a.lo<=0&a.hi>=0)=0;
 case 'sqrt'
  assert(all(a.lo>=0,'all'),'baseline:sqrt','Negative square root input.');
  lo=sqrt(a.lo);hi=sqrt(a.hi);
 otherwise,error('baseline:intervalOperation','Unknown operation %s',op)
end
c=struct('lo',-nextup(-lo),'hi',nextup(hi));
if any(strcmp(op,{'sqrt','square'})),c.lo=max(c.lo,0);end
assert(all(~isnan(c.lo)&~isnan(c.hi)&c.lo<=c.hi,'all'),'baseline:interval','Invalid interval.');
end
function y=nextup(x)
sz=size(x);x=x(:);y=x;finite=isfinite(x);v=x(finite);
u=typecast(v,'uint64');pos=v>0;neg=v<0;zer=v==0;
u(pos)=u(pos)+uint64(1);u(neg)=u(neg)-uint64(1);u(zer)=uint64(1);
y(finite)=typecast(u,'double');y(x==-inf)=-realmax;y=reshape(y,sz);
end
