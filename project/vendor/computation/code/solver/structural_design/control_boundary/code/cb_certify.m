function certificate=cb_certify(h,options,mode)
if nargin<3,mode='continuous';end
options=direction_default_direction_options(options);
if ~isfield(options,'GridStepDeg'),options.GridStepDeg=1;end
if ~isfield(options,'InitialSpatialEdges'),options.InitialSpatialEdges=[0 1];end
if ~isfield(options,'DecisionThreshold'),options.DecisionThreshold=NaN;end
if ~isfield(options,'ActiveMetrics'),options.ActiveMetrics=1:3;end
active=options.ActiveMetrics;assert(isequal(active,[1 3])||isequal(active,1:3));
started=tic;range=deg2rad(options.AngularRangeDeg);
assert(range(2)-range(1)<=2*pi+1e-12);
if strcmp(mode,'continuous')
    t=range(1):deg2rad(options.InitialStepDeg):range(2);
    if t(end)<range(2),t(end+1)=range(2);end
    angleBoxes=[t(1:end-1).',t(2:end).'];
elseif strcmp(mode,'grid')
    t=deg2rad(options.AngularRangeDeg(1):options.GridStepDeg:options.AngularRangeDeg(2));
    if abs(t(end)-t(1)-2*pi)<1e-12,t=t(1:end-1);end
    angleBoxes=[t(:),t(:)];
else,error('interaction:Mode','Unknown angular domain mode');end
s=options.InitialSpatialEdges;assert(s(1)==0&&s(end)==1&&all(diff(s)>0));
boxes=zeros(options.MaxIntervals,4);bounds=zeros(options.MaxIntervals,3);
groupBounds=zeros(options.MaxIntervals,h.NumberOfGroups,2);
lower=[-inf -inf -inf];where=zeros(3,3);nLeaf=0;nBound=0;nPoint=0;
for i=1:size(angleBoxes,1)
    for j=1:numel(s)-1
        nLeaf=nLeaf+1;assert(nLeaf<=options.MaxIntervals);
        b=[angleBoxes(i,:),s(j:j+1)];boxes(nLeaf,:)=b;
        [bounds(nLeaf,:),g]=member_box_bound(h,b(1),b(2),b(3),b(4),options);
        groupBounds(nLeaf,:,:)=reshape(g,1,h.NumberOfGroups,2);
        [l,w,np]=member_box_sample(h,b);nPoint=nPoint+np;take=l>lower;lower(take)=l(take);where(take,:)=w(take,:);
    end
end
nBound=nLeaf;reason='';iterations=0;
while true
    up=max(bounds(1:nLeaf,:),[],1);gap=max(0,up-lower);
    if isfinite(options.DecisionThreshold)
        if all(up(active)<=options.DecisionThreshold),reason='upper-proves-decision-threshold';break;end
        if any(lower(active)>options.DecisionThreshold),reason='lower-proves-decision-threshold';break;end
    end
    if ~isfinite(options.DecisionThreshold)&&all(isfinite(lower(active)))&&all(gap(active)<=options.AbsoluteTolerance),reason='tolerance';break;end
    if any(isinf(lower(active))),reason='sampled-infinite-response';break;end
    priority=max(bounds(1:nLeaf,active)-lower(active),[],2);[~,which]=max(priority);b=boxes(which,:);
    tm=b(1)+(b(2)-b(1))/2;sm=b(3)+(b(4)-b(3))/2;
    hasAngle=tm>b(1)&&tm<b(2);hasSpatial=sm>b(3)&&sm<b(4);
    if ~hasAngle&&~hasSpatial,reason='floating-point-resolution';break;end
    needed=2*hasSpatial+2*hasAngle;
    if nBound+needed>options.MaxIntervals,reason='box-budget';break;end
    candidates=zeros(0,4);spatialIndices=[];angleIndices=[];
    if hasSpatial
        spatialIndices=[1 2];candidates=[b(1:2),b(3),sm;b(1:2),sm,b(4)];
    end
    if hasAngle
        angleIndices=size(candidates,1)+[1 2];
        candidates=[candidates;b(1),tm,b(3:4);tm,b(2),b(3:4)];
    end
    ub=zeros(needed,3);gu=zeros(needed,h.NumberOfGroups,2);
    for k=1:needed
        c=candidates(k,:);[child,g]=member_box_bound(h,c(1),c(2),c(3),c(4),options);
        ub(k,:)=min(child,bounds(which,:));
        gu(k,:,:)=min(reshape(g,1,h.NumberOfGroups,2),groupBounds(which,:,:));
    end
    nBound=nBound+needed;
    if ~hasSpatial,chosen=angleIndices;
    elseif ~hasAngle,chosen=spatialIndices;
    else
        spatialScore=max(max(ub(spatialIndices,active),[],1)-lower(active));
        angleScore=max(max(ub(angleIndices,active),[],1)-lower(active));
        parentScore=max(bounds(which,active)-lower(active));
        scale=max(1,max(abs([spatialScore angleScore parentScore])));
        noProgress=min(spatialScore,angleScore)>=parentScore-64*eps(scale);
        tied=(spatialScore==angleScore)||abs(spatialScore-angleScore)<=64*eps(scale);
        if noProgress||tied
            if (b(2)-b(1))/deg2rad(options.InitialStepDeg)>=(b(4)-b(3)),chosen=angleIndices;
            else,chosen=spatialIndices;end
        elseif angleScore<spatialScore,chosen=angleIndices;
        else,chosen=spatialIndices;end
    end
    for k=1:2
        if k==1,target=which;else,nLeaf=nLeaf+1;target=nLeaf;end
        index=chosen(k);boxes(target,:)=candidates(index,:);bounds(target,:)=ub(index,:);groupBounds(target,:,:)=gu(index,:,:);
        [l,w,np]=member_box_sample(h,candidates(index,:));nPoint=nPoint+np;take=l>lower;lower(take)=l(take);where(take,:)=w(take,:);
    end
    iterations=iterations+1;
    if options.Verbose&&mod(iterations,500)==0,fprintf('Interaction boxes=%d gap=%.4g\n',nBound,max(gap));end
end
up=max(bounds(1:nLeaf,:),[],1);gap=max(0,up-lower);
converged=isfinite(lower)&isfinite(up)&gap<=options.AbsoluteTolerance;
threshold=1+h.Config.Optimization.GrowTolerance;names=["Strength";"Stability";"TopDrift"];
status=repmat("unresolved",3,1);status(converged.')="converged";
station=where(:,2);station(3)=NaN;element=nan(3,1);loadCase=ones(3,1);
for k=1:2,element(k)=h.ElementIndex(where(k,3));loadCase(k)=h.LoadCaseIndex(where(k,3));end
loadCase(3)=where(3,3);
certificate.Summary=table(names,lower.',up.',gap.',rad2deg(where(:,1)),station,element,loadCase, ...
    converged.',up.'<=threshold,lower.'>threshold,status,'VariableNames', ...
    {'Metric','LowerBound','UpperBound','Gap','SampledCriticalAngle_deg','SampledCriticalStation', ...
    'CriticalElementID','CriticalLoadCase','Converged','UpperProvesFeasible','LowerProvesViolation','Status'});
certificate.GroupUpper=reshape(max(groupBounds(1:nLeaf,:,:),[],1),h.NumberOfGroups,2);
certificate.AllThreeConverged=all(converged);certificate.AllThreeUpperProveFeasible=all(up<=threshold);
certificate.AnyLowerProvesViolation=any(lower>threshold);certificate.FatigueCertified=false;
certificate.AllConstraintsCertified=false;certificate.Scope=['Pointwise full-member strength/stability and linear top drift; angular domain: ',mode];
certificate.SubdivisionMethod='representable-midpoint-and-parent-enclosure';
certificate.BoundQualification='Bernstein/harmonic real-arithmetic enclosures with floating-point margin, not directed-rounding interval arithmetic.';
certificate.StopReason=reason;certificate.IntervalEvaluations=nBound;certificate.PointEvaluations=nPoint;
certificate.LeafCount=nLeaf;certificate.ElapsedSeconds=toc(started);certificate.AbsoluteTolerance=options.AbsoluteTolerance;
certificate.AngularRangeDeg=options.AngularRangeDeg;certificate.AngularDomainMode=mode;
certificate.ActiveMetrics=active;
certificate.DecisionThreshold=options.DecisionThreshold;
certificate.DecisionAccepted=isfinite(options.DecisionThreshold)&&all(up(active)<=options.DecisionThreshold);
certificate.DecisionRejected=isfinite(options.DecisionThreshold)&&any(lower(active)>options.DecisionThreshold);
certificate.DecisionResolved=certificate.DecisionAccepted||certificate.DecisionRejected;
certificate.Leaves=array2table([rad2deg(boxes(1:nLeaf,1:2)),boxes(1:nLeaf,3:4),bounds(1:nLeaf,:)], ...
    'VariableNames',{'ThetaLeft_deg','ThetaRight_deg','StationLeft','StationRight','StrengthUpper','StabilityUpper','DriftUpper'});
end
