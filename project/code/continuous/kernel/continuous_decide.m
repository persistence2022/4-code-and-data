function result=continuous_decide(field,tau,opts)
if nargin<3,opts=struct;end
opts=defaults(opts);z=baseline_canonical_field(field);
assert(isscalar(tau)&&isfinite(tau),'baseline:threshold','Finite scalar threshold required.');
assert(any(strcmp(opts.Method,{'poly','norm'})),'baseline:method','Unknown method.');
assert(any(strcmp(opts.Target,{'both','J','R'})),'baseline:target','Unknown target.');
started=tic;domain=h1_transfer_domain(z.P,z.NE);
result=struct('Method',opts.Method,'Threshold',tau,'Domain',domain,'J',[],'R',[], ...
 'InputSemantics','Exact supplied binary64 coefficients; AlphaNumerator/AlphaDenominator interpreted as an exact ratio.', ...
 'Arithmetic','One-adjacent-number outward enclosure of each elementary operation; no FE/model uncertainty included.');
for target={'J','R'}
 kind=target{1};if ~strcmp(opts.Target,'both')&&~strcmp(opts.Target,kind),continue;end
 if ~strcmp(domain.Status,'eligible')
  q=empty_result(kind);q.StopReason='domain_rejected';q.DomainEligible=false;
 elseif tau<0
  q=empty_result(kind);q.Decision=-1;q.Lower=0;q.StopReason='nonnegative_interaction_exceeds_negative_threshold';q.DomainEligible=true;
 else
  q=run_target(z,tau,kind,opts);q.DomainEligible=true;
 end
 result.(kind)=q;
end
result.Seconds=toc(started);
end
function out=run_target(z,tau,kind,opt)
started=tic;out=empty_result(kind);queue={};
for sigma=[1,-1]
 if strcmp(opt.Method,'poly')
  p=continuous_margin_polynomials(z,tau,kind,sigma);p=to_bernstein(p);
  pieces=split_packet(p,2);
 else,pieces={[],[]};end
 queue{end+1}=struct('Box',[0,1,-1,0,sigma],'Packet',pieces{1},'Depth',0);
 queue{end+1}=struct('Box',[0,1,0,1,sigma],'Packet',pieces{2},'Depth',0);
end
out.SetupSeconds=toc(started);knownUpper=-inf;unfinished=0;depthUnresolved=0;
while ~isempty(queue)
 if out.BoxesEvaluated>=opt.MaxBoxes,out.StopReason='box_budget';break;end
 if toc(started)>=opt.MaxSeconds,out.StopReason='time_budget';break;end
 node=queue{end};queue(end)=[];b=node.Box;out.BoxesEvaluated=out.BoxesEvaluated+1;
 out.MaximumDepth=max(out.MaximumDepth,node.Depth);
 if strcmp(opt.Method,'norm')
  q=h1_cell(z,b,kind);lower=q.Lower;witness=q.Witness;pass=q.Upper<=tau;
  out.PointEvaluations=out.PointEvaluations+q.PointEvaluations;knownUpper=max(knownUpper,q.Upper);
  if strcmp(kind,'R'),out.InteractionProbes=out.InteractionProbes+q.PointEvaluations/2;
  else,out.InteractionProbes=out.InteractionProbes+q.PointEvaluations;end
 else
  [pass,crossed,margin]=certify_packet(node.Packet,tau);
  out.ClippingCrossedBoxes=out.ClippingCrossedBoxes+crossed;
  if pass,lower=-inf;witness=[NaN,NaN,NaN];
  elseif opt.Witnesses
   [lower,witness,calls]=probe(z,b,kind);out.InteractionProbes=out.InteractionProbes+calls;
   if strcmp(kind,'R'),out.PointEvaluations=out.PointEvaluations+2*calls;
   else,out.PointEvaluations=out.PointEvaluations+calls;end
  else,lower=-inf;witness=[NaN,NaN,NaN];end
 end
 if lower>out.Lower,out.Lower=lower;out.Witness=witness;end
 if lower>tau,out.Decision=-1;out.StopReason='strict_interval_witness';break;end
 if pass,out.CertifiedBoxes=out.CertifiedBoxes+1;continue;end
 if node.Depth>=opt.MaxDepth,depthUnresolved=depthUnresolved+1;continue;end
 dim=1;if strcmp(kind,'R')||b(4)-b(3)>b(2)-b(1),dim=2;end
 if dim==1
  mid=(b(1)+b(2))/2;
  if mid==b(1)||mid==b(2),depthUnresolved=depthUnresolved+1;continue;end
  childboxes=[b(1),mid,b(3:5);mid,b(2:5)];
 else
  mid=(b(3)+b(4))/2;
  if mid==b(3)||mid==b(4),depthUnresolved=depthUnresolved+1;continue;end
  childboxes=[b(1:3),mid,b(5);b(1:2),mid,b(4:5)];
 end
 if strcmp(opt.Method,'poly'),packets=split_packet(node.Packet,dim);else,packets={[],[]};end
 for i=1:2,queue{end+1}=struct('Box',childboxes(i,:),'Packet',packets{i},'Depth',node.Depth+1);end
 out.Refinements=out.Refinements+1;
end
unfinished=numel(queue)+depthUnresolved;out.UnresolvedBoxes=unfinished;
if out.Decision==0&&isempty(queue)&&depthUnresolved==0,out.Decision=1;out.Upper=tau;out.StopReason='all_cells_certified';end
if out.Decision==0&&depthUnresolved>0&&isempty(queue),out.StopReason='depth_or_arithmetic_resolution';end
if out.Decision==1,out.Upper=min(out.Upper,tau);end
out.Seconds=toc(started);
end
function [ok,crossed,margin]=certify_packet(p,tau)
ok=true;crossed=0;margin=inf;
for k=1:numel(p.Raw)
 raw=continuous_poly('bounds',p.Raw{k});g=continuous_poly('bounds',p.Guard{k});
 c=continuous_poly('bounds',p.Compression{k});t=continuous_poly('bounds',p.Tension{k});
 if raw(2)<=0,accept=tau>=0&&t(1)>=0;margin=min(margin,t(1));
 elseif raw(1)>=0,accept=g(1)>=0&&c(1)>=0;margin=min(margin,c(1));
 else,crossed=crossed+1;accept=tau>=0&&g(1)>=0&&c(1)>=0&&t(1)>=0;margin=min([margin,c(1),t(1)]);
 end
 ok=ok&&accept;
end
end
function [lower,witness,calls]=probe(z,b,kind)
if strcmp(kind,'J'),pts=[b(1),b(3);b(1),b(4);b(2),b(3);b(2),b(4);(b(1)+b(2))/2,(b(3)+b(4))/2];
else,pts=[0,b(3);0,(b(3)+b(4))/2;0,b(4)];end
lower=-inf;witness=[NaN,NaN,NaN];calls=size(pts,1);
for k=1:calls
 q=baseline_point(z,pts(k,1),pts(k,2),b(5),kind);
 if q.lo>lower,lower=q.lo;witness=[pts(k,:),b(5)];end
end
end
function p=to_bernstein(p)
for name={'Raw','Guard','Compression','Tension'}
 n=name{1};for k=1:numel(p.(n))
 src=duplicate_source(p.Kind,n,k);
 if src<k,p.(n){k}=p.(n){src};else,p.(n){k}=continuous_poly('bernstein',p.(n){k},[0,1,-1,1]);end
 end
end
end
function pieces=split_packet(p,dim)
a=p;b=p;
for name={'Raw','Guard','Compression','Tension'}
 n=name{1};for k=1:numel(p.(n))
 src=duplicate_source(p.Kind,n,k);
 if src<k,a.(n){k}=a.(n){src};b.(n){k}=b.(n){src};else,v=continuous_poly('split',p.(n){k},dim);a.(n){k}=v{1};b.(n){k}=v{2};end
 end
end
pieces={a,b};
end
function o=defaults(o)
d=struct('Method','poly','Target','both','MaxBoxes',4096,'MaxDepth',32,'MaxSeconds',inf,'Witnesses',true);
for n=fieldnames(d).',if ~isfield(o,n{1}),o.(n{1})=d.(n{1});end,end
end
function o=empty_result(kind)
o=struct('Kind',kind,'Decision',0,'Lower',-inf,'Upper',inf,'Witness',[NaN,NaN,NaN], ...
 'StopReason','not_started','DomainEligible',false,'BoxesEvaluated',0,'CertifiedBoxes',0,'ClippingCrossedBoxes',0, ...
 'PointEvaluations',0,'InteractionProbes',0,'Refinements',0,'MaximumDepth',0,'UnresolvedBoxes',0,'SetupSeconds',0,'Seconds',0);
end
function src=duplicate_source(kind,name,k)
src=k;
if strcmp(kind,'R')
 if any(strcmp(name,{'Raw','Guard'})),map=[1,1,3,3];src=map(k);
 elseif strcmp(name,'Tension'),map=[1,2,1,2];src=map(k);end
end
end
