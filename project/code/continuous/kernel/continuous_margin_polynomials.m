function packet=continuous_margin_polynomials(z,tau,kind,sigma)
z=baseline_canonical_field(z);assert(isscalar(tau)&&isfinite(tau));assert(abs(sigma)==1);
q=baseline_iv('point',[1,0,1]);q2=sq(q);q4=sq(q2);
alpha=baseline_iv('div',baseline_iv('div',z.AlphaNumerator,z.AlphaDenominator),z.NE);
arInv=baseline_iv('div',1,z.Ar);br2=baseline_iv('square',z.Br);
p0=angular(z.P(1,:),sigma);p1=angular(z.P(2,:),sigma);
m0=cell(1,2);m1=m0;cv=m0;
for k=1:2,m0{k}=angular(z.M0(k,:),sigma);m1{k}=angular(z.M1(k,:),sigma);cv{k}=angular(z.C(k,:),sigma);end
if strcmp(kind,'J')
 pn={rows(p0,sub(p1,p0))};mn=cell(1,2);
 for k=1:2,mn{k}=rows(m0{k},add(sub(m1{k},m0{k}),scale(cv{k},4)),scale(cv{k},-4));end
 mm={add(sq(mn{1}),sq(mn{2}))};pairs=[0,0];
elseif strcmp(kind,'R')
 pn={p0,p0,p1,p1};m00=add(sq(m0{1}),sq(m0{2}));m11=add(sq(m1{1}),sq(m1{2}));mm={m00,m11,m00,m11};pairs=[1,1;1,2;2,1;2,2];
else,error('baseline:target','Target must be J or R.');end
packet=struct('Raw',{pn},'Guard',{{}},'Compression',{{}},'Tension',{{}},'Kind',kind,'Sigma',sigma,'Tau',tau,'Pairs',pairs);
for i=1:numel(pn)
 guard=sub(scale(q,tau),scale(pn{i},arInv));den=sub(q,scale(pn{i},alpha));
 bend=mul(q2,mm{i});
 packet.Guard{i}=guard;
 packet.Compression{i}=sub(scale(mul(sq(den),sq(guard)),br2),bend);
 packet.Tension{i}=sub(scale(q4,baseline_iv('mul',br2,baseline_iv('square',tau))),bend);
end
end
function p=angular(h,sig)
a=add(h(1),baseline_iv('mul',sig,h(2)));b=baseline_iv('mul',2*sig,h(3));c=sub(h(1),baseline_iv('mul',sig,h(2)));
p=struct('lo',[a.lo,b.lo,c.lo],'hi',[a.hi,b.hi,c.hi]);
end
function c=rows(varargin)
c=struct('lo',[],'hi',[]);for k=1:nargin,c.lo=[c.lo;varargin{k}.lo];c.hi=[c.hi;varargin{k}.hi];end
end
function c=add(a,b),c=continuous_poly('add',a,b);end
function c=sub(a,b),c=continuous_poly('sub',a,b);end
function c=mul(a,b),c=continuous_poly('mul',a,b);end
function c=scale(a,b),c=continuous_poly('scale',a,b);end
function c=sq(a),c=continuous_poly('square',a);end
