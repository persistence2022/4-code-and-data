function result=h1_enclose(z,cfg,kind,adaptive,remainingSeconds,seed)
started=tic;
if nargin<5,remainingSeconds=inf;end
if nargin<6,seed=[];end
if strcmp(kind,'J'),ns=cfg.Predictor.SpaceSegments;limit=cfg.Reference.JMaxLeaves;
else,ns=1;limit=cfg.Reference.RMaxLeaves;end
nt=cfg.Predictor.TIntervalsPerChart;
assert(mod(nt,2)==0,'h1:angularPartition','t=0 must be a partition boundary.');
sv=linspace(0,1,ns+1);tv=linspace(-1,1,nt+1);
boxes=zeros(0,5);upper=zeros(0,1);lower=-inf;witness=[NaN,NaN,NaN];evaluations=0;calls=0;
reused=adaptive && ~isempty(seed);
if reused
    boxes=seed.Boxes;upper=seed.CellUpper;lower=seed.Lower;witness=seed.Witness;
else
 for sig=[1,-1]
    for is=1:ns
        for it=1:nt
            box=[sv(is),sv(is+1),tv(it),tv(it+1),sig];
            q=h1_cell(z,box,kind);boxes(end+1,:)=box;upper(end+1,1)=q.Upper;
            if q.Lower>lower,lower=q.Lower;witness=q.Witness;end
            evaluations=evaluations+q.PointEvaluations;calls=calls+1;
        end
    end
 end
end
stop='fixed_budget_completed';iterations=0;
while adaptive
    [ub,i]=max(upper);
    target=cfg.Reference.AbsoluteGap+cfg.Reference.RelativeGap*max(abs(lower),abs(ub));
    if ub-lower<=target,stop='gap_reached';break;end
    if size(boxes,1)>=limit,stop='leaf_budget';break;end
    if toc(started)>=remainingSeconds,stop='time_budget';break;end
    box=boxes(i,:);
    parentUpper=upper(i);
    if strcmp(kind,'R') || box(2)-box(1)<box(4)-box(3)
        mid=(box(3)+box(4))/2;children=[box(1:3),mid,box(5);box(1:2),mid,box(4:5)];
    else
        mid=(box(1)+box(2))/2;children=[box(1),mid,box(3:5);mid,box(2:5)];
    end
    for c=1:2
        q=h1_cell(z,children(c,:),kind);calls=calls+1;evaluations=evaluations+q.PointEvaluations;
        assert(q.Lower<=parentUpper,'h1:parentContainment','Child witness exceeds valid parent upper.');
        if c==1,boxes(i,:)=children(c,:);upper(i)=min(parentUpper,q.Upper);
        else,boxes(end+1,:)=children(c,:);upper(end+1)=min(parentUpper,q.Upper);end
        if q.Lower>lower,lower=q.Lower;witness=q.Witness;end
    end
    iterations=iterations+1;
end
ub=max(upper);
assert(lower<=ub,'h1:globalContainment','Global witness exceeds upper enclosure.');
result=struct('Lower',lower,'Upper',ub,'Gap',ub-lower,'Witness',witness,'StopReason',stop, ...
    'Leaves',size(boxes,1),'CellCalls',calls,'PointEvaluations',evaluations,'Refinements',iterations, ...
    'Seconds',toc(started),'Adaptive',logical(adaptive),'GapReached',strcmp(stop,'gap_reached'), ...
    'ReusedPreliminary',reused,'Boxes',boxes,'CellUpper',upper);
end
