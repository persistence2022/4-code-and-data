function report = baseline_structure(mode,config)
if nargin<1,mode="preflight";end
if nargin<2,config=struct();end
config=baseline_structure_config(config);baseline_structure_setup(config);
switch lower(string(mode))
 case "preflight", report=baseline_structure_preflight(config);
 case "smoke"
  c=config;c.CaseIndices=config.CaseIndices(1);c.Repetitions=1;
  c.OutputRoot=fullfile(config.OutputRoot,'smoke');
  if ~isfolder(c.OutputRoot),mkdir(c.OutputRoot);end
  report.Benchmark=baseline_structure_benchmark(c);
  c.MaximumUnique=1;report.CommonNine=baseline_structure_common9(c);
  baseline_structure_json(fullfile(c.OutputRoot,'smoke.json'),report);
 case "benchmark",report=baseline_structure_benchmark(config);
 case "common9",report=baseline_structure_common9(config);
 case "profile",report=baseline_structure_profile(config);
 case "summarize",report=baseline_structure_summary(config);
 otherwise,error('baseline:StructureMode','Unknown structure mode: %s',mode);
end
end
function c=baseline_structure_config(c)
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));
d=struct('ComputationRoot',fullfile(stage,'vendor','computation'), ...
 'InteractionRoot',fullfile(stage,'vendor','interaction','code'), ...
 'HistoricalStatesRoot',fullfile(stage,'vendor','interaction','benchmark','states'), ...
 'OutputRoot',fullfile(stage,'results','structure'), ...
 'CaseIndices',[],'Repetitions',3,'AbsoluteTolerance',1e-5, ...
 'MaxIntervals',20000,'InitialStepDeg',30, ...
 'DecisionThreshold',1+1e-8,'Resume',true,'MaximumUnique',inf, ...
 'PinLogicalProcessor',0,'Warmup',true,'ProfileCaseIndex',3);
for f=fieldnames(d).',if ~isfield(c,f{1}),c.(f{1})=d.(f{1});end,end
if isempty(c.CaseIndices)
 A=readtable(fullfile(c.ComputationRoot,'data','derived', ...
  'response_tables','S4','all_searches.csv'),TextType='string');
 c.CaseIndices=sort(A.CaseIndex(A.Partition=="test"&A.Arm=="a11")).';
end
assert(isscalar(c.Repetitions)&&c.Repetitions>=1&&fix(c.Repetitions)==c.Repetitions);
assert(c.AbsoluteTolerance>0&&c.MaxIntervals>=12&&c.InitialStepDeg>0);
assert(c.DecisionThreshold>0&&isfinite(c.DecisionThreshold));
assert(all(c.CaseIndices>=1)&&numel(unique(c.CaseIndices))==numel(c.CaseIndices));
end
function baseline_structure_setup(c)
assert(isfolder(c.ComputationRoot)&&isfolder(c.InteractionRoot));
if ~isfolder(c.OutputRoot),mkdir(c.OutputRoot);end
addpath(fullfile(c.ComputationRoot,'code','matlab'));
addpath(genpath(fullfile(c.ComputationRoot,'code','solver')));
addpath(c.InteractionRoot,'-begin');maxNumCompThreads(1);
end
function report=baseline_structure_preflight(c)
report=struct('MATLAB',version,'Release',version('-release'),'Computer',computer, ...
 'SerialThreads',maxNumCompThreads,'Config',c,'SingleThreadTimingRequired',true, ...
 'Task','Fresh threshold/full-gap paired states and common-nine physical returns', ...
 'NewKernelInstalledInSearch',false,'HistoricalSearchTraceRequired',false);
for name={'interaction_certify','interaction_state','design_evaluate','member_box_bound','endpoint_certify'}
 p=which(name{1});assert(~isempty(p));report.Functions.(name{1})=p;
end
report.SourceSignature=baseline_structure_signature(c);
baseline_structure_json(fullfile(c.OutputRoot,'preflight.json'),report);
end
function report=baseline_structure_benchmark(c)
folder=fullfile(c.OutputRoot,'benchmark');if ~isfolder(folder),mkdir(folder);end
source=baseline_structure_signature(c);pin=baseline_structure_pin(c);
names=["BR-full-gap","BR-threshold"];
opts=direction_default_direction_options(struct('InitialStepDeg',c.InitialStepDeg, ...
 'AbsoluteTolerance',c.AbsoluteTolerance,'MaxIntervals',c.MaxIntervals, ...
 'DecisionThreshold',NaN));
key=baseline_structure_hash(jsonencode(struct('Source',source,'Options',opts, ...
 'Threshold',c.DecisionThreshold,'Names',names)));
rows=table();stateRows=table();warmRows=table();
for k=1:numel(c.CaseIndices)
 ci=c.CaseIndices(k);stateFile=fullfile(c.HistoricalStatesRoot,sprintf('state_%02d.mat',ci));
 started=tic;v=load(stateFile,'h');loadSeconds=toc(started);h=v.h;
 if isfield(h,'System'),h=rmfield(h,'System');end
 stateSHA=baseline_structure_filehash(stateFile);
 stateRows=[stateRows;table(ci,string(stateSHA),loadSeconds,h.NumberOfElements, ...
  h.NumberOfLoadCases,h.NumberOfGroups,VariableNames={'CaseIndex','StateSHA256', ...
  'LoadSeconds','Elements','LoadRows','Groups'})];
 if c.Warmup
  w=opts;w.MaxIntervals=64;
  for m=1:2
   if m==2,w.DecisionThreshold=c.DecisionThreshold;else,w.DecisionThreshold=NaN;end
   timer=tic;q=interaction_certify(h,w,'BR');secs=toc(timer);
   warmRows=[warmRows;baseline_structure_benchrow(ci,names(m),0,m,q,secs,c.DecisionThreshold)];
  end
 end
 for repetition=1:c.Repetitions
  order=mod((0:1)+k+repetition-2,2)+1;
  for pos=1:2
   m=order(pos);file=fullfile(folder,sprintf('case_%02d_rep_%02d_method_%d.mat',ci,repetition,m));
   signature=baseline_structure_hash([key,stateSHA,sprintf('%d/%d/%d',ci,repetition,m)]);
   if c.Resume&&baseline_structure_cache_valid(file,signature)
    v=load(file,'payload');row=v.payload.Row;
   else
    o=opts;if m==2,o.DecisionThreshold=c.DecisionThreshold;end
    timer=tic;q=interaction_certify(h,o,'BR');secs=toc(timer);
    row=baseline_structure_benchrow(ci,names(m),repetition,pos,q,secs,c.DecisionThreshold);
    payload=struct('Row',row,'Summary',q.Summary,'GroupUpper',q.GroupUpper, ...
     'Options',o,'InputStateSHA256',stateSHA,'SourceSignature',source);
    baseline_structure_checkpoint(file,payload,signature);
   end
   rows=[rows;row];
   writetable(rows,fullfile(folder,'paired_timing_rows.csv'));
   fprintf('S2 STRUCTURE case %d rep %d %s %.6g s (%s)\n',ci,repetition,names(m),row.Seconds,row.StopReason);
  end
 end
 writetable(stateRows,fullfile(folder,'state_inputs.csv'));
 writetable(warmRows,fullfile(folder,'warmup_rows.csv'));
end
pairs=table();
for ci=c.CaseIndices
 for rep=1:c.Repetitions
  a=rows(rows.CaseIndex==ci&rows.Repetition==rep&rows.Method==names(1),:);
  b=rows(rows.CaseIndex==ci&rows.Repetition==rep&rows.Method==names(2),:);
  assert(height(a)==1&&height(b)==1);
  overlap=all(a{1,{'Lower1','Lower2','Lower3'}}<=b{1,{'Upper1','Upper2','Upper3'}}+1e-12) ...
   &&all(b{1,{'Lower1','Lower2','Lower3'}}<=a{1,{'Upper1','Upper2','Upper3'}}+1e-12);
  pairs=[pairs;table(ci,rep,a.Seconds,b.Seconds,a.Seconds/b.Seconds, ...
   a.Decision,b.Decision,a.Decision==b.Decision,a.Decision~="unresolved",overlap, ...
   a.BoxEvaluations,b.BoxEvaluations,VariableNames={'CaseIndex','Repetition', ...
   'FullGapSeconds','ThresholdSeconds','FullGapOverThreshold','FullGapDecision', ...
   'ThresholdDecision','DecisionsMatch','ReferenceResolved','IntervalsOverlap', ...
   'FullGapBoxes','ThresholdBoxes'})];
 end
end
writetable(pairs,fullfile(folder,'paired_decision_validation.csv'));
assert(all(pairs.IntervalsOverlap),'baseline:StructuralOverlap','Paired state intervals disagree.');
assert(all(pairs.DecisionsMatch(pairs.ReferenceResolved)),'baseline:StructuralDecision','Threshold decision differs.');
report=struct('Status','COMPLETE','States',numel(c.CaseIndices),'Rows',height(rows), ...
 'Repetitions',c.Repetitions,'SourceSignature',source,'AffinityPinned',pin, ...
 'AllPairedIntervalsOverlap',all(pairs.IntervalsOverlap), ...
 'AllResolvedReferenceDecisionsMatch',all(pairs.DecisionsMatch(pairs.ReferenceResolved)), ...
 'ReferenceUnresolvedPairs',sum(~pairs.ReferenceResolved), ...
 'MedianPairedFullGapOverThreshold',median(pairs.FullGapOverThreshold), ...
 'TotalTimedEvaluatorSeconds',sum(rows.Seconds),'TotalWarmupSeconds',sum(warmRows.Seconds), ...
 'TimingScope','Only C1/C2/C5 shared certifier; stored harmonic states; excludes FE, C3/C4/C6/C7/C8/C9 and search.', ...
 'BoundQualification','Fixed baseline floating-point margins; not directed-rounding interval arithmetic.', ...
 'DecisionThreshold',c.DecisionThreshold,'OptimizationTrajectoryReplayed',false);
baseline_structure_json(fullfile(folder,'summary.json'),report);
end
function row=baseline_structure_benchrow(ci,method,rep,pos,q,secs,threshold)
lo=q.Summary.LowerBound;up=q.Summary.UpperBound;decision="unresolved";
if all(up<=threshold),decision="pass";elseif any(lo>threshold),decision="violation";end
row=table(ci,string(method),rep,pos,secs,q.IntervalEvaluations,q.PointEvaluations, ...
 q.AllThreeConverged,decision,string(q.StopReason),lo(1),lo(2),lo(3), ...
 up(1),up(2),up(3),VariableNames={'CaseIndex','Method','Repetition','OrderPosition', ...
 'Seconds','BoxEvaluations','PointEvaluations','AccuracyConverged','Decision', ...
 'StopReason','Lower1','Lower2','Lower3','Upper1','Upper2','Upper3'});
end
function report=baseline_structure_common9(c)
folder=fullfile(c.OutputRoot,'common9');if ~isfolder(folder),mkdir(folder);end
source=baseline_structure_signature(c);p=design_protocol();
path=fullfile(c.ComputationRoot,'data','derived','response_tables','S4');
T=readtable(fullfile(path,'design_identities.csv'),TextType='string');
C=readtable(fullfile(path,'common_constraints.csv'),TextType='string');
A=readtable(fullfile(path,'all_searches.csv'),TextType='string');
cache=containers.Map;rows=table();constraintRows=table();physicalRows=table();fresh=0;uniqueCount=0;
for i=1:height(T)
 identity=char(T.CaseName(i)+"|"+T.OrderedGroupKey(i));
 if isKey(cache,identity),value=cache(identity);
 else
  uniqueCount=uniqueCount+1;if uniqueCount>c.MaximumUnique,break;end
  file=fullfile(folder,sprintf('physical_%03d.mat',uniqueCount));
  signature=baseline_structure_hash([source,identity,jsonencode(p)]);
  if c.Resume&&baseline_structure_cache_valid(file,signature)
   v=load(file,'payload');value=v.payload;
  else
   timer=tic;[model,sections,ids,cfg]=baseline_structure_design(c,T(i,:));inputSeconds=toc(timer);
   timer=tic;q=design_evaluate(model,sections,ids,cfg,p,true);seconds=toc(timer);fresh=fresh+1;
   value=struct('Evaluation',q,'Seconds',seconds,'InputSeconds',inputSeconds, ...
    'Identity',identity,'PhysicalIndex',uniqueCount,'SourceSignature',source);
   baseline_structure_checkpoint(file,value,signature);
  end
  cache(identity)=value;
  q=value.Evaluation;
  physicalRows=[physicalRows;table(uniqueCount,T.CaseIndex(i),T.CaseName(i),T.Arm(i), ...
   string(identity),value.InputSeconds,value.Seconds,q.Diagnostics.MaximumBasisReducedResidual, ...
   q.Diagnostics.ConditionEstimate,VariableNames={'PhysicalIndex','CaseIndex','CaseName', ...
   'RepresentativeArm','PhysicalIdentity','InputSeconds','EvaluatorSeconds','BasisResidual','ConditionEstimate'})];
  fprintf('S2 COMMON9 physical %d/174 case %d %s %.5g s\n',uniqueCount,T.CaseIndex(i),T.Arm(i),value.Seconds);
 end
 q=value.Evaluation;old=sortrows(C(C.CaseName==T.CaseName(i)&C.Arm==T.Arm(i),:),'ConstraintID');
 ar=A(A.CaseName==T.CaseName(i)&A.Arm==T.Arm(i),:);assert(height(old)==9&&height(ar)==1);
 lo=q.ConstraintTable.Lower;up=q.ConstraintTable.Upper;
 loMatch=(lo==old.Lower)|(isfinite(lo)&isfinite(old.Lower)&abs(lo-old.Lower)<=1e-8+1e-10*abs(old.Lower));
 upMatch=(up==old.Upper)|(isfinite(up)&isfinite(old.Upper)&abs(up-old.Upper)<=1e-8+1e-10*abs(old.Upper));
 diff=[lo-old.Lower;up-old.Upper];diff(isnan(diff)&[lo==old.Lower;up==old.Upper])=0;
 status="unresolved";if q.Feasible,status="pass";elseif any(q.ConstraintTable.Status=="violation"),status="violation";end
 row=table(i,value.PhysicalIndex,T.CaseIndex(i),T.CaseName(i),T.Arm(i),status, ...
  string(ar.CommonNineStatus),q.Mass_kg,ar.Mass_kg,abs(q.Mass_kg-ar.Mass_kg), ...
  max(abs(diff)),all(loMatch&upMatch),all(q.ConstraintTable.Status==old.Status), ...
  status==ar.CommonNineStatus,VariableNames={'InputRow','PhysicalIndex','CaseIndex','CaseName', ...
  'Arm','FreshStatus','StoredStatus','FreshMass_kg','StoredMass_kg','MassError_kg', ...
  'MaxBoundError','BoundsMatchTolerance','ConstraintClassesMatch','CommonStatusMatch'});
 rows=[rows;row];
 z=q.ConstraintTable;z.InputRow=repmat(i,9,1);z.PhysicalIndex=repmat(value.PhysicalIndex,9,1);
 z.CaseIndex=repmat(T.CaseIndex(i),9,1);z.Arm=repmat(T.Arm(i),9,1);
 constraintRows=[constraintRows;z];
 writetable(rows,fullfile(folder,'all_returned_comparisons.csv'));
 writetable(physicalRows,fullfile(folder,'unique_physical_evaluations.csv'));
 writetable(constraintRows,fullfile(folder,'fresh_nine_constraints.csv'));
end
assert(all(rows.ConstraintClassesMatch)&&all(rows.CommonStatusMatch),'baseline:CommonNine','Common-nine classes changed.');
assert(all(rows.BoundsMatchTolerance),'baseline:CommonNineNumerics','Common-nine bounds differ from fixed reference.');
report=struct('Status','COMPLETE_SELECTED_SCOPE','ReturnedRows',height(rows), ...
 'UniquePhysicalEvaluations',height(physicalRows),'FreshThisInvocation',fresh, ...
 'All240RowsAnd174Unique',height(rows)==240&&height(physicalRows)==174, ...
 'AllCommonStatusMatch',all(rows.CommonStatusMatch),'AllConstraintClassesMatch',all(rows.ConstraintClassesMatch), ...
 'AllBoundsMatchTolerance',all(rows.BoundsMatchTolerance),'MaximumMassError_kg',max(rows.MassError_kg), ...
 'MaximumBoundError',max(rows.MaxBoundError),'TotalEvaluatorSeconds',sum(physicalRows.EvaluatorSeconds), ...
 'MaximumBasisReducedResidual',max(physicalRows.BasisResidual), ...
 'MaximumConditionEstimate',max(physicalRows.ConditionEstimate),'SourceSignature',source, ...
 'Interpretation','Fresh reconstruction and replay with fixed kernels; numerical reproducibility, not independent physics or a new optimization run.');
if report.All240RowsAnd174Unique,report.Status='COMPLETE_FULL_COHORT';end
baseline_structure_json(fullfile(folder,'summary.json'),report);
end
function [model,sections,ids,cfg]=baseline_structure_design(c,row)
prepared=jsondecode(fileread(fullfile(c.ComputationRoot,'config','prepared_models.json')));
run=jsondecode(fileread(fullfile(c.ComputationRoot,'config','run_config.json')));
rec=prepared(strcmp({prepared.CaseName},row.CaseName));assert(isscalar(rec));
v=load(fullfile(c.ComputationRoot,rec.InputPath),'model','sections','cfg');model=v.model;sections=v.sections;
cfg=clean_normalize_material_table(v.cfg,sections);
cfg.Fatigue.MarkovWorkbook=fullfile(c.ComputationRoot,run.MarkovWorkbook);
cfg.Frequency.TubularWorkbook=fullfile(c.ComputationRoot,run.TubularWorkbook);
chunks=split(row.OrderedGroupKey,';');ids=zeros(height(model.Groups),1);assert(numel(chunks)==numel(ids));
for g=1:numel(chunks)
 x=str2double(split(chunks(g),':'));assert(numel(x)==3&&x(1)==g);
 idx=find(abs(sections.D_mm-x(2))<1e-9&abs(sections.T_mm-x(3))<1e-9);
 assert(isscalar(idx));ids(g)=idx;
end
end
function report=baseline_structure_profile(c)
folder=fullfile(c.OutputRoot,'profile');if ~isfolder(folder),mkdir(folder);end
file=fullfile(c.ComputationRoot,'data','derived','response_tables','S4','design_identities.csv');
T=readtable(file,TextType='string');row=T(T.CaseIndex==c.ProfileCaseIndex&T.Arm=="a11",:);assert(height(row)==1);
[model,sections,ids,cfg]=baseline_structure_design(c,row);
profile clear;profile on -nohistory;stopper=onCleanup(@()profile('off'));
q=design_evaluate(model,sections,ids,cfg,design_protocol(),true);
profile off;v=profile('info');save(fullfile(folder,'matlab_profile.mat'),'v','-v7');
F=v.FunctionTable;names=string({F.FunctionName}).';total=[F.TotalTime].';calls=[F.NumCalls].';self=total;
for i=1:numel(F),if ~isempty(F(i).Children),self(i)=max(0,total(i)-sum([F(i).Children.TotalTime]));end,end
tab=table(names,calls,total,self,VariableNames={'Function','Calls','InclusiveProfileSeconds','ExclusiveProfileSeconds'});
tab=sortrows(tab,'ExclusiveProfileSeconds','descend');writetable(tab,fullfile(folder,'function_costs.csv'));
report=struct('Status','COMPLETE','CaseIndex',c.ProfileCaseIndex,'Arm','a11', ...
 'ProfiledCommonNineStatus',string(q.ConstraintTable.Status.'), ...
 'SharedContinuousMetricFunctions',{{'member_box_bound','member_box_sample','member_point','member_action_coefficients'}}, ...
 'FEFunction','direction_direction_harmonics','JointPointMetrics',{{'C1 strength','C2 stability','C5 top drift'}}, ...
 'ThresholdAndGroupUpperDifferentProducts',true, ...
 'TimingQualification','MATLAB profiler overhead present; attribution only. Shared bound functions are not J-exclusive cost.', ...
 'SearchIntegration','No replacement in repair GroupRatio or GroupGoverning; Boolean equivalence alone does not prove identical search.');
baseline_structure_json(fullfile(folder,'summary.json'),report);
end
function report=baseline_structure_summary(c)
report=struct('Generated',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
for part={'benchmark','common9','profile'}
 f=fullfile(c.OutputRoot,part{1},'summary.json');if isfile(f),report.(part{1})=jsondecode(fileread(f));end
end
baseline_structure_json(fullfile(c.OutputRoot,'structure_summary.json'),report);
end
function signature=baseline_structure_signature(c)
files=[dir(fullfile(c.ComputationRoot,'code','**','*.m'));dir(fullfile(c.InteractionRoot,'*.m')); ...
 dir(fullfile(c.ComputationRoot,'config','*.json'));dir(fullfile(c.ComputationRoot,'data','raw','**','*.xlsx')); ...
 dir(fullfile(c.ComputationRoot,'data','derived','prepared_models','**','*.mat')); ...
 dir(fullfile(c.ComputationRoot,'data','derived','response_tables','S4','*.csv'))];
files=[files;dir([mfilename('fullpath') '.m'])];
names=strings(numel(files),1);hashes=names;
for i=1:numel(files),names(i)=string(fullfile(files(i).folder,files(i).name));hashes(i)=baseline_structure_filehash(names(i));end
names=replace(names,string(c.ComputationRoot),'<computation>');names=replace(names,string(c.InteractionRoot),'<interaction>');
names=replace(names,string(fileparts(mfilename('fullpath'))),'<structure>');
tab=sortrows(table(names,hashes),1);signature=baseline_structure_hash(strjoin(tab.names+"="+tab.hashes,newline));
end
function pinned=baseline_structure_pin(c)
pinned=false;try
 if c.PinLogicalProcessor>=0&&ispc
  p=System.Diagnostics.Process.GetCurrentProcess();p.ProcessorAffinity=System.IntPtr(2^c.PinLogicalProcessor);pinned=true;
 end
catch ME,warning('baseline:Affinity','Affinity not pinned: %s',ME.message);end
end
function valid=baseline_structure_cache_valid(file,signature)
valid=false;seal=[file '.json'];if ~isfile(file)||~isfile(seal),return;end
v=jsondecode(fileread(seal));valid=strcmp(v.Signature,signature)&&strcmp(v.SHA256,baseline_structure_filehash(file));
end
function baseline_structure_checkpoint(file,payload,signature)
temp=[file '.tmp'];save(temp,'payload','-v7');movefile(temp,file,'f');
baseline_structure_json([file '.json'],struct('Signature',signature,'SHA256',baseline_structure_filehash(file)));
end
function baseline_structure_json(file,value)
temp=[file '.tmp'];f=fopen(temp,'w','n','UTF-8');assert(f>=0);cleanup=onCleanup(@()fclose(f));
fprintf(f,'%s',jsonencode(value,PrettyPrint=true));clear cleanup;movefile(temp,file,'f');
end
function h=baseline_structure_filehash(file)
f=fopen(file,'rb');assert(f>=0);cleanup=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),b=fread(f,1024*1024,'*uint8');if ~isempty(b),md.update(b);end,end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function h=baseline_structure_hash(text)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(text),'UTF-8'));
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
