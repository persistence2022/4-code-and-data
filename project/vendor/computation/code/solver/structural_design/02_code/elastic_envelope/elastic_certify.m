function cert=elastic_certify(h,model,sections,ids,options)
if nargin<5,options=struct;end
e=elastic_prepare(h,model,sections,ids);started=tic;
defaults=struct('AngularRangeDeg',[0 360],'InitialStepDeg',45, ...
 'InitialSpatialEdges',[0 1],'AbsoluteTolerance',1e-5,'NumericMargin',1e-12, ...
 'MaxIntervals',20000,'DecisionThreshold',1+1e-8,'AcceptanceThreshold',1+1e-8,'ReturnLeaves',false);
fields=fieldnames(defaults);for k=1:numel(fields),f=fields{k};if ~isfield(options,f),options.(f)=defaults.(f);end,end
assert(numel(options.AngularRangeDeg)==2&&all(isfinite(options.AngularRangeDeg))&&diff(options.AngularRangeDeg)>0&&diff(options.AngularRangeDeg)<=360);
assert(options.InitialStepDeg>0&&isfinite(options.InitialStepDeg)&&options.AbsoluteTolerance>0&&isfinite(options.AbsoluteTolerance));
assert(options.NumericMargin>=0&&isfinite(options.NumericMargin)&&options.MaxIntervals>=2&&options.MaxIntervals==fix(options.MaxIntervals));
assert(isscalar(options.DecisionThreshold)&&(~isfinite(options.DecisionThreshold)&&isnan(options.DecisionThreshold)||options.DecisionThreshold>0));
s=options.InitialSpatialEdges;assert(s(1)==0&&s(end)==1&&all(diff(s)>0));
t=options.AngularRangeDeg(1):options.InitialStepDeg:options.AngularRangeDeg(2);if t(end)<options.AngularRangeDeg(2),t(end+1)=options.AngularRangeDeg(2);end;t=deg2rad(t);
maxBox=options.MaxIntervals;boxes=zeros(maxBox,4);bounds=zeros(maxBox,1);groupBounds=zeros(maxBox,e.NumberOfGroups);
lower=-inf;where=zeros(1,3);groupLower=zeros(e.NumberOfGroups,1);nLeaf=0;nBound=0;nPoint=0;
for i=1:numel(t)-1
 for j=1:numel(s)-1
  nLeaf=nLeaf+1;assert(nLeaf<=maxBox,'elastic:InitialBudget','Initial boxes exceed budget.');b=[t(i:i+1),s(j:j+1)];boxes(nLeaf,:)=b;
  [bounds(nLeaf),gu]=elastic_box_bound(e,b,options.NumericMargin);groupBounds(nLeaf,:)=gu.';
  [v,w,gl,np]=elastic_box_sample(e,b);if v>lower,lower=v;where=w;end;groupLower=max(groupLower,gl);nPoint=nPoint+np;
 end
end
nBound=nLeaf;reason='';
while true
 upper=max(bounds(1:nLeaf));gap=max(0,upper-lower);
 if isfinite(options.DecisionThreshold)
  if upper<=options.DecisionThreshold,reason='upper-proves-threshold';break;end
  if lower>options.DecisionThreshold,reason='lower-proves-threshold';break;end
 elseif gap<=options.AbsoluteTolerance,reason='tolerance';break
 end
 [~,which]=max(bounds(1:nLeaf));b=boxes(which,:);tm=b(1)+(b(2)-b(1))/2;sm=b(3)+(b(4)-b(3))/2;
 hasT=tm>b(1)&&tm<b(2);hasS=sm>b(3)&&sm<b(4);
 if ~hasT&&~hasS,reason='floating-point-resolution';break;end
 needed=2*hasT+2*hasS;if nBound+needed>maxBox,reason='box-budget';break;end
 cb=zeros(0,4);si=[];ti=[];
 if hasS,si=[1 2];cb=[b(1:2),b(3),sm;b(1:2),sm,b(4)];end
 if hasT,ti=size(cb,1)+[1 2];cb=[cb;b(1),tm,b(3:4);tm,b(2),b(3:4)];end
 ub=zeros(needed,1);gb=zeros(needed,e.NumberOfGroups);
 for k=1:needed
  [v,g]=elastic_box_bound(e,cb(k,:),options.NumericMargin);ub(k)=min(v,bounds(which));gb(k,:)=min(g.',groupBounds(which,:));
 end
 nBound=nBound+needed;
 if ~hasT,chosen=si;elseif ~hasS,chosen=ti;else
  vs=max(ub(si));vt=max(ub(ti));scale=max(1,max(abs([vs vt bounds(which)])));
  if abs(vs-vt)<=64*eps(scale)||min(vs,vt)>=bounds(which)-64*eps(scale)
   if (b(2)-b(1))/deg2rad(options.InitialStepDeg)>=(b(4)-b(3)),chosen=ti;else,chosen=si;end
  elseif vt<vs,chosen=ti;else,chosen=si;end
 end
 for k=1:2
  if k==1,target=which;else,nLeaf=nLeaf+1;target=nLeaf;end
  ix=chosen(k);boxes(target,:)=cb(ix,:);bounds(target)=ub(ix);groupBounds(target,:)=gb(ix,:);
  [v,w,gl,np]=elastic_box_sample(e,cb(ix,:));if v>lower,lower=v;where=w;end;groupLower=max(groupLower,gl);nPoint=nPoint+np;
 end
end
upper=max(bounds(1:nLeaf));groupUpper=max(groupBounds(1:nLeaf,:),[],1).';
threshold=options.AcceptanceThreshold;if isfinite(options.DecisionThreshold),threshold=options.DecisionThreshold;end
status="unresolved";if upper<=threshold,status="pass";elseif lower>threshold,status="violation";end
cert=struct('Metric',"ElasticCombinedBeamGuard",'Lower',lower,'Upper',upper,'Gap',max(0,upper-lower), ...
 'DecisionStatus',status,'GroupLower',groupLower,'GroupUpper',groupUpper,'BoxEvaluations',nBound,'PointEvaluations',nPoint,'LeafCount',nLeaf, ...
 'StopReason',string(reason),'CriticalAngle_deg',rad2deg(where(1)),'CriticalStation',where(2), ...
 'CriticalElementID',e.ElementIndex(where(3)),'CriticalLoadCase',e.LoadCaseIndex(where(3)), ...
 'Converged',upper-lower<=options.AbsoluteTolerance,'DecisionThreshold',threshold,'Options',options,'ElapsedSeconds',toc(started));
cert.Scope="Continuous declared angular domain and s in[0,1]; elastic normal/torsion plus Jourawski width-averaged transverse shear guard; gamma=1.";
cert.BoundQualification="Real-arithmetic Bernstein/harmonic enclosure with numeric margin; not directed-rounding verified intervals.";
cert.FullNormativeCHSCapacity=false;cert.ActionConvention=e.Convention;
if options.ReturnLeaves,cert.Leaves=array2table([rad2deg(boxes(1:nLeaf,1:2)),boxes(1:nLeaf,3:4),bounds(1:nLeaf)], ...
 'VariableNames',{'ThetaLeft_deg','ThetaRight_deg','StationLeft','StationRight','GuardUpper'});end
end
