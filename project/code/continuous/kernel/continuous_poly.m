function c=continuous_poly(op,a,b)
if nargin<3,b=[];end
if ~isstruct(a),a=baseline_iv('point',a);end
switch op
 case {'add','sub'}
  if ~isstruct(b),b=baseline_iv('point',b);end
  n=max(size(a.lo),size(b.lo));a=pad(a,n);b=pad(b,n);c=baseline_iv(op,a,b);
 case 'scale',c=baseline_iv('mul',a,b);
 case 'mul'
  if ~isstruct(b),b=baseline_iv('point',b);end
  n=size(a.lo)+size(b.lo)-1;c=baseline_iv('point',zeros(n));
  for i=1:size(a.lo,1)
   for j=1:size(a.lo,2)
    if a.lo(i,j)==0&&a.hi(i,j)==0,continue;end
    ix=i:(i+size(b.lo,1)-1);jx=j:(j+size(b.lo,2)-1);
    term=baseline_iv('mul',struct('lo',a.lo(i,j),'hi',a.hi(i,j)),b);
    old=struct('lo',c.lo(ix,jx),'hi',c.hi(ix,jx));v=baseline_iv('add',old,term);
    c.lo(ix,jx)=v.lo;c.hi(ix,jx)=v.hi;
   end
  end
 case 'square',c=continuous_poly('mul',a,a);
 case 'bernstein'
  c=oneaxis(a,b(1),b(2),1);c=oneaxis(c,b(3),b(4),2);
 case 'split'
  if b==2,a=trans(a);end
  n=size(a.lo,1)-1;left=a;right=a;work=a;
  for k=1:n
   u=struct('lo',work.lo(1:end-1,:),'hi',work.hi(1:end-1,:));
   v=struct('lo',work.lo(2:end,:),'hi',work.hi(2:end,:));
   work=baseline_iv('mul',baseline_iv('add',u,v),0.5);
   left.lo(k+1,:)=work.lo(1,:);left.hi(k+1,:)=work.hi(1,:);
   right.lo(n-k+1,:)=work.lo(end,:);right.hi(n-k+1,:)=work.hi(end,:);
  end
  if b==2,left=trans(left);right=trans(right);end
  c={left,right};
 case 'bounds',c=[min(a.lo,[],'all'),max(a.hi,[],'all')];
 otherwise,error('baseline:polyOperation','Unknown operation %s',op)
end
end
function c=pad(a,n)
c=baseline_iv('point',zeros(n));c.lo(1:size(a.lo,1),1:size(a.lo,2))=a.lo;c.hi(1:size(a.hi,1),1:size(a.hi,2))=a.hi;
end
function a=trans(a),a.lo=a.lo.';a.hi=a.hi.';end
function out=oneaxis(a,x0,x1,dim)
if dim==2,a=trans(a);end
n=size(a.lo,1)-1;m=size(a.lo,2);power=baseline_iv('point',zeros(n+1,m));
weights=axis_weights(n,x0,x1);
for j=0:n
 for k=j:n
  w=weights.Restriction{j+1,k+1};
  row=struct('lo',a.lo(k+1,:),'hi',a.hi(k+1,:));
  term=baseline_iv('mul',row,w);old=struct('lo',power.lo(j+1,:),'hi',power.hi(j+1,:));
  v=baseline_iv('add',old,term);power.lo(j+1,:)=v.lo;power.hi(j+1,:)=v.hi;
 end
end
out=baseline_iv('point',zeros(n+1,m));
for i=0:n
 for j=0:i
  w=weights.Bernstein{i+1,j+1};
  row=struct('lo',power.lo(j+1,:),'hi',power.hi(j+1,:));
  v=baseline_iv('add',struct('lo',out.lo(i+1,:),'hi',out.hi(i+1,:)),baseline_iv('mul',w,row));
  out.lo(i+1,:)=v.lo;out.hi(i+1,:)=v.hi;
 end
end
if dim==2,out=trans(out);end
end
function w=axis_weights(n,x0,x1)
persistent keys values
if isempty(keys),keys={};values={};end
key=[sprintf('%d:',n),num2hex(x0),':',num2hex(x1)];
k=find(strcmp(keys,key),1);
if ~isempty(k),w=values{k};return;end
d=baseline_iv('sub',x1,x0);xp=cell(1,n+1);dp=xp;xp{1}=baseline_iv('point',1);dp{1}=xp{1};
for k=1:n,xp{k+1}=baseline_iv('mul',xp{k},x0);dp{k+1}=baseline_iv('mul',dp{k},d);end
w=struct('Restriction',{cell(n+1)},'Bernstein',{cell(n+1)});
for j=0:n
 for k=j:n
  w.Restriction{j+1,k+1}=baseline_iv('mul',nchoosek(k,j),baseline_iv('mul',xp{k-j+1},dp{j+1}));
 end
end
for i=0:n
 for j=0:i
  w.Bernstein{i+1,j+1}=baseline_iv('div',nchoosek(i,j),nchoosek(n,j));
 end
end
keys{end+1}=key;values{end+1}=w;
end
