function cert=endpoint_certify(h,options)
if nargin<2,options=struct();end
options=direction_default_direction_options(options);
if ~isfield(options,'DecisionThreshold'),options.DecisionThreshold=NaN;end
if ~isfield(options,'AcceptanceThreshold'),options.AcceptanceThreshold=1+1e-8;end
n=h.NumberOfElements;nc=h.NumberOfLoadCases;ng=h.NumberOfGroups;
assert(isscalar(n)&&isscalar(nc)&&isscalar(ng)&&isreal([n,nc,ng])&&all(isfinite([n,nc,ng])),'endpoint:Input','Finite real scalar dimensions required.');
assert(all([n,nc,ng]>=1)&&all(fix([n,nc,ng])==[n,nc,ng]),'endpoint:Input','Positive integer dimensions required.');
for f={'ActionI0','ActionIc','ActionIs','ActionJ0','ActionJc','ActionJs'}
    a=h.(f{1});assert(isnumeric(a)&&isreal(a)&&isequal(size(a),[3,n*nc])&&all(isfinite(a),'all'),'endpoint:Input','Finite real end-action harmonics required.');
end
for f={'Phi','AxialScale','BendingScale','NEuler'}
    a=h.(f{1});assert(isnumeric(a)&&isreal(a)&&isequal(size(a),[1,n*nc])&&all(isfinite(a)&a>0),'endpoint:Input','Positive finite property rows required.');
end
assert(isnumeric(h.GroupID)&&isreal(h.GroupID)&&isequal(size(h.GroupID),[n,1])&&all(isfinite(h.GroupID))&&all(h.GroupID>=1&h.GroupID<=ng&h.GroupID==fix(h.GroupID)),'endpoint:Input','Valid group mapping required.');
assert(isequal(h.ElementIndex,repmat(1:n,1,nc))&&isequal(h.LoadCaseIndex,repelem(1:nc,n)),'endpoint:Input','Element and load-case indices must match the declared harmonic layout.');
assert(all(isfinite(h.Phi.*h.AxialScale))&&all(h.Phi.*h.AxialScale>0),'endpoint:Input','Axial resistance scale must remain positive finite.');
for field={'InitialStepDeg','AbsoluteTolerance','MaxIntervals','NumericMargin','DecisionThreshold','AcceptanceThreshold'}
    value=options.(field{1});assert(isnumeric(value)&&isreal(value)&&isscalar(value),'endpoint:Options','Each scalar option must be numeric and real.');
end
assert(isnumeric(options.AngularRangeDeg)&&isreal(options.AngularRangeDeg)&&isvector(options.AngularRangeDeg)&&numel(options.AngularRangeDeg)==2,'endpoint:Options','The angular domain must be a real numeric two-vector.');
assert(isfinite(options.InitialStepDeg)&&options.InitialStepDeg>0&&isfinite(options.AbsoluteTolerance)&&options.AbsoluteTolerance>0);
assert(isfinite(options.MaxIntervals)&&options.MaxIntervals==fix(options.MaxIntervals)&&options.MaxIntervals>=2);
assert(isfinite(options.NumericMargin)&&options.NumericMargin>=0);
d=options.DecisionThreshold;assert(isscalar(d)&&(isnan(d)||(isfinite(d)&&d>0)));
assert(isscalar(options.AcceptanceThreshold)&&isfinite(options.AcceptanceThreshold)&&options.AcceptanceThreshold>0);
range=deg2rad(options.AngularRangeDeg);assert(numel(range)==2&&all(isfinite(range))&&range(2)>range(1)&&diff(range)<=2*pi+1e-12);
started=tic;t=range(1):deg2rad(options.InitialStepDeg):range(2);if t(end)<range(2),t(end+1)=range(2);end
maxBox=options.MaxIntervals;boxes=zeros(maxBox,2);ub=zeros(maxBox,1);gu=zeros(maxBox,ng);
nLeaf=numel(t)-1;assert(nLeaf<=maxBox);lower=-inf;groupLower=zeros(ng,1);where=[0 0 0 0];nPoint=0;
for k=1:nLeaf
    boxes(k,:)=t(k:k+1);[ub(k),g]=endpoint_bound(h,t(k),t(k+1),options.NumericMargin);gu(k,:)=g.';sample(boxes(k,:));
end
nBound=nLeaf;reason='';
while true
    upper=max(ub(1:nLeaf));gap=upper-lower;
    if isfinite(d)
        if upper<=d,reason='upper-proves-threshold';break;end
        if lower>d,reason='lower-proves-threshold';break;end
    elseif isfinite(gap)&&gap<=options.AbsoluteTolerance
        reason='tolerance';break
    end
    if isinf(lower),reason='sampled-Euler-domain-violation';break;end
    if nBound+2>maxBox,reason='bound-call-budget';break;end
    [~,j]=max(ub(1:nLeaf));b=boxes(j,:);middle=b(1)+(b(2)-b(1))/2;
    if middle<=b(1)||middle>=b(2),reason='floating-point-resolution';break;end
    parentUpper=ub(j);parentGroup=gu(j,:);children=[b(1),middle;middle,b(2)];
    for k=1:2
        if k==1,target=j;else,nLeaf=nLeaf+1;target=nLeaf;end
        [v,g]=endpoint_bound(h,children(k,1),children(k,2),options.NumericMargin);
        boxes(target,:)=children(k,:);ub(target)=min(v,parentUpper);gu(target,:)=min(g.',parentGroup);sample(children(k,:));
    end
    nBound=nBound+2;
end
upper=max(ub(1:nLeaf));assert(~isnan(lower)&&~isnan(upper),'endpoint:EnclosureContradiction','NaN final interval.');
groupUpper=max(gu(1:nLeaf,:),[],1).';
finiteGroups=isfinite(groupLower);assert(all(groupLower(finiteGroups)<=groupUpper(finiteGroups)+1e-10*max(1,abs(groupLower(finiteGroups))))&&all(isinf(groupUpper(~finiteGroups))),'endpoint:EnclosureContradiction','Group lower bound exceeds upper bound.');
if isinf(lower)
    assert(isinf(upper),'endpoint:EnclosureContradiction','Infinite witness needs an infinite upper bound.');
else
    assert(lower<=upper+1e-10*max(1,abs(lower)),'endpoint:EnclosureContradiction','Lower bound exceeds upper bound.');
end
threshold=options.AcceptanceThreshold;if isfinite(d),threshold=d;end
status="unresolved";if upper<=threshold,status="pass";elseif lower>threshold,status="violation";end
cert=struct('Metric',"MemberEndStabilityEnvelope",'Lower',lower,'Upper',upper,'Gap',upper-lower, ...
    'Converged',isfinite(upper)&&isfinite(lower)&&upper-lower<=options.AbsoluteTolerance, ...
    'DecisionStatus',status,'GroupLower',groupLower,'GroupUpper',groupUpper, ...
    'CriticalAngle_deg',rad2deg(where(1)),'CriticalElementID',h.ElementIndex(where(2)), ...
    'CriticalLoadCase',h.LoadCaseIndex(where(2)),'CompressionEnd',where(3),'MomentEnd',where(4), ...
    'BoxEvaluations',nBound,'PointEvaluations',nPoint,'LeafCount',nLeaf,'StopReason',string(reason), ...
    'Options',options,'Seconds',toc(started));
cert.Scope='At common theta: separate maximum compressive force and resultant end moment; beta=gamma=1, declared phi, eta and positive Euler domain.';
cert.BoundQualification='Real-arithmetic monotone/harmonic enclosure with floating-point margin.';
cert.Leaves=array2table([rad2deg(boxes(1:nLeaf,:)),ub(1:nLeaf)],VariableNames={'ThetaLeft_deg','ThetaRight_deg','Upper'});
    function sample(b)
        for angle=[b(1),b(1)+(b(2)-b(1))/2,b(2)]
            [v,~,~,ne,me]=endpoint_point(h,angle);[m,index]=max(v);
            if m>lower,lower=m;where=[angle,index,ne(index),me(index)];end
            gl=accumarray(h.GroupID,max(reshape(v,n,[]),[],2),[ng,1],@max,0);groupLower=max(groupLower,gl);
            nPoint=nPoint+1;
        end
    end
end
