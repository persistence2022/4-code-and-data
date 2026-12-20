function out=baseline_point(z,s,t,sigma,kind)
z=baseline_canonical_field(z);tt=baseline_iv('square',t);q=baseline_iv('add',1,tt);
co=baseline_iv('div',baseline_iv('mul',sigma,baseline_iv('sub',1,tt)),q);
si=baseline_iv('div',baseline_iv('mul',2*sigma,t),q);h={baseline_iv('point',1),co,si};
p=cell(1,2);m=cell(2,2);c=cell(1,2);
for e=1:2,p{e}=harm(z.P(e,:),h);end
for k=1:2,m{1,k}=harm(z.M0(k,:),h);m{2,k}=harm(z.M1(k,:),h);c{k}=harm(z.C(k,:),h);end
if strcmp(kind,'J')
 px=baseline_iv('add',baseline_iv('mul',baseline_iv('sub',1,s),p{1}),baseline_iv('mul',s,p{2}));px.lo=max(0,px.lo);px.hi=max(0,px.hi);
 v=cell(1,2);
 for k=1:2,v{k}=baseline_iv('add',baseline_iv('add',baseline_iv('mul',baseline_iv('sub',1,s),m{1,k}),baseline_iv('mul',s,m{2,k})),baseline_iv('mul',baseline_iv('mul',4*s,baseline_iv('sub',1,s)),c{k}));end
 out=inter(z,px,normiv(v));
else
 for e=1:2,p{e}.lo=max(0,p{e}.lo);p{e}.hi=max(0,p{e}.hi);end
 px=struct('lo',max(p{1}.lo,p{2}.lo),'hi',max(p{1}.hi,p{2}.hi));b0=normiv(m(1,:));b1=normiv(m(2,:));
 b=struct('lo',max(b0.lo,b1.lo),'hi',max(b0.hi,b1.hi));out=inter(z,px,b);
end
end
function q=harm(c,h),q=baseline_iv('point',0);for i=1:3,q=baseline_iv('add',q,baseline_iv('mul',c(i),h{i}));end,end
function q=normiv(v),q=baseline_iv('add',baseline_iv('square',v{1}),baseline_iv('square',v{2}));q.lo=max(q.lo,0);q=baseline_iv('sqrt',q);end
function q=inter(z,p,b)
a=baseline_iv('div',baseline_iv('div',z.AlphaNumerator,z.AlphaDenominator),z.NE);
q=baseline_iv('add',baseline_iv('div',p,z.Ar),baseline_iv('div',b,baseline_iv('mul',z.Br,baseline_iv('sub',1,baseline_iv('mul',a,p)))));
end
