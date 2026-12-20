function report=h1_domain_smoke(dataRoot,outputFolder)
here=fileparts(mfilename('fullpath'));addpath(here);addpath(fullfile(here,'regression'));
if ~isfolder(outputFolder),mkdir(outputFolder);end
cfg=struct('Predictor',struct('SpaceSegments',4,'TIntervalsPerChart',4), ...
    'Reference',struct('JMaxLeaves',4096,'RMaxLeaves',1024,'AbsoluteGap',1e-7,'RelativeGap',1e-7));
z=struct('ID','REGRESSION','P',repmat([.75,.173,.173],2,1),'M0',zeros(2,3), ...
    'M1',zeros(2,3),'C',zeros(2,3),'NE',1,'Ar',1,'Br',1,'L',1,'AlphaNumerator',22,'AlphaDenominator',25);
tests=struct('Name',{},'Passed',{},'Detail',{});
oldErr=capture(@()h1_cell_reference(z,[0,.25,0,.5,1],'J'));
record('Original admissible-field failure reproduced',strcmp(oldErr,'h1:domain'),oldErr);
for target={'J','R'}
    q=h1_enclose(z,cfg,target{1},false);truth=.75+sqrt(2)*.173;
    record(['Admissible harmonic witness initializes: ',target{1}],isfinite(q.Upper)&&q.Lower<=truth&&q.Upper>=truth,q);
end
q=h1_enclose(z,cfg,'J',true,10);truth=.75+sqrt(2)*.173;
record('Adaptive admissible witness reaches target',q.GapReached && q.Lower<=truth && q.Upper>=truth,q);
u=typecast(typecast(1,'uint64')-uint64(1),'double');near=z;near.P=repmat([u,0,0],2,1);
q=h1_enclose(near,cfg,'J',false);
record('Next binary64 value below NE remains admissible',isfinite(q.Upper)&&q.Lower<=u&&q.Upper>=u,struct('P',u,'Bound',q));
invalid=z;invalid.P=repmat([1,0,0],2,1);
record('Constant compression equal to NE is rejected',strcmp(capture(@()h1_enclose(invalid,cfg,'J',false)),'h1:domain'),'P=NE');
invalid.P=repmat([1+eps(1),0,0],2,1);
record('Constant compression above NE is rejected',strcmp(capture(@()h1_enclose(invalid,cfg,'J',false)),'h1:domain'),'P=NE+eps(NE)');
invalid.P=repmat([.76,.173,.173],2,1);
record('Harmonic compression crossing NE is rejected',strcmp(capture(@()h1_enclose(invalid,cfg,'J',false)),'h1:domain'),.76+sqrt(2)*.173);
uncertain=z;v=typecast(typecast(.75,'uint64')-uint64(1),'double');uncertain.P=repmat([v,.25,0],2,1);
d=h1_transfer_domain(uncertain.P,1);err=capture(@()h1_enclose(uncertain,cfg,'J',false));
record('Unresolved near-boundary interval has explicit precision status',strcmp(d.Status,'noteligible_domain_precision_unresolved')&&strcmp(err,'h1:domainPrecision'),struct('ExactDyadicMaximum',v+.25,'Domain',d,'Error',err));
ordinary=z;ordinary.P=repmat([.5,.1,.1],2,1);ordinary.M0=[.1,.1,.05;.02,.01,.01];ordinary.M1=ordinary.M0/2;ordinary.C=ordinary.M0/4;
a=h1_cell_reference(ordinary,[0,1,0,.5,1],'J');b=h1_cell(ordinary,[0,1,0,.5,1],'J');
record('Original safe-cell structure remains bitwise identical',isequaln(a,b),a);
fixtures=jsondecode(fileread(fullfile(dataRoot,'domain_regression_fields.json')));
popNames={'constructed_304','tower_1536'};comparisons=0;population=cell(1,2);
boxes=[0,.25,-1,-.5,1;.5,.75,0,.5,1;.75,1,.5,1,-1];
for populationIndex=1:numel(popNames)
    ok=true;indices=[];
    for i=1:numel(fixtures)
        if iscell(fixtures),item=fixtures{i};else,item=fixtures(i);end
        if ~strcmp(item.Population,popNames{populationIndex}),continue;end
        state=item.Field;indices(end+1)=item.Index;
        for target={'J','R'}
            for ib=1:size(boxes,1)
                box=boxes(ib,:);if strcmp(target{1},'R'),box(1:2)=[0,1];end
                a=h1_cell_reference(state,box,target{1});b=h1_cell(state,box,target{1});
                ok=ok&&isequaln(a,b);comparisons=comparisons+1;
            end
        end
    end
    population{populationIndex}=struct('Name',popNames{populationIndex},'SelectedIndices',indices,'SelectedFields',numel(indices),'Cells',numel(indices)*6,'AllFieldsEqual',ok);
    record(['Reference/generalized source-population full-cell equality: ',popNames{populationIndex}],ok,population{populationIndex});
end
report=struct('Status','PASS','MatlabVersion',version,'GeneralizedKernel',which('h1_cell'), ...
    'Tests',tests,'SourcePopulationFullCellComparisons',comparisons,'Populations',{population},'AllPassed',all([tests.Passed]));
if ~report.AllPassed,report.Status='ISSUES';end
fid=fopen(fullfile(outputFolder,'domain_repair_tests.json'),'w','n','UTF-8');fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);
assert(report.AllPassed,'domain:domainTests','A targeted domain repair test failed.');
fprintf('DOMAIN_REGRESSION_PASS: %d tests; %d reference/generalized complete-cell comparisons.\n',numel(tests),comparisons);
    function record(name,passed,detail)
        tests(end+1)=struct('Name',name,'Passed',passed,'Detail',detail);
    end
end
function id=capture(f)
try,f();id='';catch ME,id=ME.identifier;end
end
