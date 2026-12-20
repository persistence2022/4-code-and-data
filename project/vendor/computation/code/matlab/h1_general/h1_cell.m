function out = h1_cell(z,box,kind)
assert(any(strcmp(kind,{'J','R'})),'h1:kind','Unknown target.');
assert(isa(z.P,'double') && isa(z.M0,'double') && isa(z.M1,'double') && isa(z.C,'double') && isequal(size(z.P),[2,3]) && isequal(size(z.M0),[2,3]) && isequal(size(z.M1),[2,3]) && isequal(size(z.C),[2,3]),'h1:coefficientSchema','Finite double coefficient matrices must be 2 by 3.');
assert(all(isfinite([z.P(:);z.M0(:);z.M1(:);z.C(:)])),'h1:coefficientFinite','Nonfinite coefficients.');
sa=box(1); sb=box(2); ta=box(3); tb=box(4); sig=box(5);
assert(0<=sa && sa<=sb && sb<=1 && -1<=ta && ta<=tb && tb<=1 && ta*tb>=0 && abs(sig)==1,'h1:cell','Invalid rational cell.');
pUpper=-inf; mUpper=0; pLower=inf;
den=bern({pt(1),pt(0),pt(1)},ta,tb);
assert(all(cellfun(@(q)q(1)>0,den)),'h1:denominator','Nonpositive rational denominator coefficient.');
for e=1:2
    hc=cell(1,3);
    s=[sa,sb];
    for k=1:3
        hc{k}=ad(mu(su(pt(1),pt(s(e))),pt(z.P(1,k))),mu(pt(s(e)),pt(z.P(2,k))));
    end
    bn=angular(hc,sig,ta,tb);
    for j=1:3
        q=dv(bn{j},den{j}); pUpper=max(pUpper,q(2)); pLower=min(pLower,q(1));
    end
end
if strcmp(kind,'R'), spatial=[0,1]; else, spatial=[sa,sb]; end
mc=cell(3,2,3);
for component=1:2
    for k=1:3
        c=pt(z.C(component,k)); m0=pt(z.M0(component,k)); m1=pt(z.M1(component,k));
        poly={m0,ad(su(m1,m0),mu(pt(4),c)),mu(pt(-4),c)};
        bs=bern(poly,spatial(1),spatial(2));
        for i=1:3, mc{i,component,k}=bs{i}; end
    end
end
if strcmp(kind,'R'), ids=[1,3]; else, ids=1:3; end
for i=ids
    ac=cell(2,3);
    for component=1:2
        coeff={mc{i,component,1},mc{i,component,2},mc{i,component,3}};
        bn=angular(coeff,sig,ta,tb);
        for j=1:3, ac{component,j}=dv(bn{j},den{j}); end
    end
    for j=1:3
        nm=vecnorm({ac{1,j},ac{2,j}}); mUpper=max(mUpper,nm(2));
    end
end
pUpper=max(0,pUpper); pLower=max(0,pLower);
if pUpper>=z.NE
    domain=h1_transfer_domain(z.P,z.NE);
    if strcmp(domain.Status,'eligible')
        pUpper=min(pUpper,domain.PositivePartGlobalMaximumInterval(2));
    elseif strcmp(domain.Status,'noteligible_Pmax_at_or_above_NE')
        error('h1:domain','The global compression maximum is at or above NE.');
    else
        error('h1:domainPrecision','The global compression interval does not establish P<NE.');
    end
end
assert(pUpper<z.NE,'h1:domain','Compression upper bound does not establish P<NE.');
u=interaction(z,pt(pUpper),pt(mUpper));
lower=-inf; witness=[NaN,NaN,NaN]; evals=0;
if strcmp(kind,'J')
    probes=[sa,ta;sa,tb;sb,ta;sb,tb;(sa+sb)/2,(ta+tb)/2];
    for k=1:size(probes,1)
        s=probes(k,1);t=probes(k,2);
        [p,m]=point_field(z,s,t,sig); q=interaction(z,p,vecnorm(m)); evals=evals+1;
        if q(1)>lower, lower=q(1);witness=[s,t,sig];end
    end
else
    for t=[ta,(ta+tb)/2,tb]
        [p0,m0]=point_field(z,0,t,sig);[p1,m1]=point_field(z,1,t,sig);
        b0=vecnorm(m0);b1=vecnorm(m1);
        q=interaction(z,[max(p0(1),p1(1)),max(p0(2),p1(2))],[max(b0(1),b1(1)),max(b0(2),b1(2))]);
        evals=evals+2;
        if q(1)>lower,lower=q(1);witness=[NaN,t,sig];end
    end
end
assert(lower<=u(2),'h1:containment','Cell witness exceeds enclosure.');
out=struct('Upper',u(2),'Lower',lower,'Witness',witness,'PointEvaluations',evals,'PBounds',[pLower,pUpper],'BUpper',mUpper);
end
function bn=angular(hc,sig,a,b)
poly={ad(hc{1},mu(pt(sig),hc{2})),mu(pt(2*sig),hc{3}),su(hc{1},mu(pt(sig),hc{2}))};
bn=bern(poly,a,b);
end
function b=bern(q,a,c)
A=pt(a);C=pt(c);
b=cell(1,3);
b{1}=ad(ad(q{1},mu(q{2},A)),mu(q{3},mu(A,A)));
b{2}=ad(ad(q{1},mu(q{2},dv(ad(A,C),pt(2)))),mu(q{3},mu(A,C)));
b{3}=ad(ad(q{1},mu(q{2},C)),mu(q{3},mu(C,C)));
end
function [p,m]=point_field(z,s,t,sig)
T=pt(t); den=ad(pt(1),mu(T,T));
co=dv(mu(pt(sig),su(pt(1),mu(T,T))),den);si=dv(mu(pt(2*sig),T),den);
h={pt(1),co,si};ends=cell(1,2);
for e=1:2
    q=pt(0);for k=1:3,q=ad(q,mu(pt(z.P(e,k)),h{k}));end;ends{e}=q;
end
p=ad(mu(su(pt(1),pt(s)),ends{1}),mu(pt(s),ends{2}));p=max(p,0);
m=cell(1,2);
for component=1:2
    v0=pt(0);v1=pt(0);cv=pt(0);
    for k=1:3
        v0=ad(v0,mu(pt(z.M0(component,k)),h{k}));v1=ad(v1,mu(pt(z.M1(component,k)),h{k}));cv=ad(cv,mu(pt(z.C(component,k)),h{k}));
    end
    m{component}=ad(ad(mu(su(pt(1),pt(s)),v0),mu(pt(s),v1)),mu(mu(mu(pt(4),pt(s)),su(pt(1),pt(s))),cv));
end
end
function f=interaction(z,p,b)
al=dv(dv(pt(z.AlphaNumerator),pt(z.AlphaDenominator)),pt(z.NE));
q=su(pt(1),mu(al,p));assert(q(1)>0,'h1:interactionDomain','Nonpositive amplification denominator.');
f=ad(dv(p,pt(z.Ar)),dv(b,mu(pt(z.Br),q)));
end
function n=vecnorm(v)
q=pt(0);for k=1:numel(v),q=ad(q,h1_iv('square',v{k}));end;q(1)=max(q(1),0);n=h1_iv('sqrt',q);
end
function z=pt(a),z=h1_iv('point',double(a));end
function z=ad(a,b),z=h1_iv('add',a,b);end
function z=su(a,b),z=h1_iv('sub',a,b);end
function z=mu(a,b),z=h1_iv('mul',a,b);end
function z=dv(a,b),z=h1_iv('div',a,b);end
