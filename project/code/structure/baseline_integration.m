function report=baseline_integration(mode,c)
if nargin<1,mode="contract";end;if nargin<2,c=struct;end
stage=fileparts(fileparts(fileparts(mfilename('fullpath'))));
d=struct('ComputationRoot',fullfile(stage,'vendor','computation'), ...
 'InteractionRoot',fullfile(stage,'vendor','interaction','code'),'KernelRoot',fullfile(stage,'code','kernel'), ...
 'StatesRoot',fullfile(stage,'vendor','interaction','benchmark','states'), ...
 'OutputRoot',fullfile(stage,'results','structure','integration'), ...
 'CaseIndices',[],'Repetitions',3,'Threshold',1+1e-8,'KernelMaxBoxes',64, ...
 'KernelMaxDepth',16,'Resume',true,'PinLogicalProcessor',0,'Warmup',true);
for f=fieldnames(d).',if ~isfield(c,f{1}),c.(f{1})=d.(f{1});end,end
if ~isfolder(c.OutputRoot),mkdir(c.OutputRoot);end
addpath(fullfile(c.ComputationRoot,'code','matlab'));addpath(genpath(fullfile(c.ComputationRoot,'code','solver')));
addpath(genpath(fullfile(c.ComputationRoot,'code','matlab','h1_general')));addpath(c.InteractionRoot);addpath(c.KernelRoot);maxNumCompThreads(1);
switch lower(string(mode))
 case "contract",report=contract(c);writejson(fullfile(c.OutputRoot,'contract.json'),report);
 case "export-development",report=development(c);
 case "benchmark",report=benchmark(c);
 otherwise,error('baseline:IntegrationMode','Unknown integration mode.');
end
end
function r=contract(c)
r=struct('Contract','Decision of shared C1/C2/C5 <= tau for a fixed supplied harmonic state', ...
 'Threshold',c.Threshold,'ReturnedProducts',{{'Decision','CertificateSource','Fallback','CostBreakdown'}}, ...
 'NotReturnedProducts',{{'All nine constraint values','GroupUpper','Repair GroupRatio','Repair GroupGoverning','Final full-accuracy intervals'}}, ...
 'PreservesGroupUpper',false,'MayReplaceOptimizationRepair',false, ...
 'WholeNineSpeedupEstablished',false,'WholeSearchSpeedupEstablished',false, ...
 'EarlyRejectProof','A rigorous J witness for one element/load field exceeding tau implies the maximum C2 exceeds tau, so the C1/C2/C5 conjunction is false.', ...
 'EarlyPassRule','No early pass from a selected field; every pass invokes the unchanged full BR threshold evaluator.', ...
 'DomainRule','Selected field must have certified Pmax<NE before new point or continuous interaction proof; otherwise fall back.', ...
 'Selection','Fixed four cardinal directions and s=0,1/2,1; choose the largest sampled C2 value. No recorded controller labels used.', ...
 'Methods',{{'BR-threshold','direct-witness-cascade','norm-cascade','poly-cascade'}}, ...
 'ExactCoefficientChoice','Original binary64 literal 0.88 is represented by AlphaNumerator=0.88 and AlphaDenominator=1 in this integration experiment.', ...
 'CertificationScope','New early rejections use outward arithmetic for supplied coefficients; fallback preserves the legacy floating-margin qualification.', ...
 'RepairSafeAlternative','To preserve the exact previous GroupUpper, the full baseline must still run after a prefilter; without a proved equivalent grouped upper product the prefilter only adds work.', ...
 'H3Acceptance','The predeclared full-design 20-percent target cannot be satisfied by this narrower Boolean experiment alone.');
end
function r=development(c)
pin(c);A=readtable(fullfile(c.ComputationRoot,'data','derived','response_tables','S4','all_searches.csv'),TextType='string');
A=sortrows(A(A.Partition=="development"&A.Arm=="a11",:),'CaseIndex');assert(height(A)==12);
records=struct([]);rows=table();
for i=1:height(A)
 timer=tic;[h,~,~,~]=interaction_state(c.ComputationRoot,A.CaseIndex(i),'a11');build=toc(timer);
 timer=tic;[z,meta]=selectfield(h);selection=toc(timer);
 rec=struct('CaseIndex',A.CaseIndex(i),'CaseName',A.CaseName(i),'Arm','a11', ...
  'Partition','development','Field',z,'Selection',meta,'BuildSeconds',build,'SelectionSeconds',selection);
 if i==1,records=rec;else,records(i)=rec;end
 rows=[rows;table(A.CaseIndex(i),A.CaseName(i),meta.ElementID,meta.LoadCase, ...
  meta.Station,meta.Theta_deg,meta.SampledValue,build,selection,VariableNames={'CaseIndex','CaseName', ...
  'ElementID','LoadCase','Station','Theta_deg','SampledValue','BuildSeconds','SelectionSeconds'})];
 fprintf('S2 DEV field %d/12 case %d build %.4gs\n',i,A.CaseIndex(i),build);
end
writejson(fullfile(c.OutputRoot,'development_fields.json'),records);writetable(rows,fullfile(c.OutputRoot,'development_fields.csv'));
r=struct('Status','COMPLETE','Records',numel(records),'Geometries',height(A),'NoTestGeometry',true, ...
 'Selection','Prespecified four cardinal directions x three stations, largest sampled pointwise stability.', ...
 'Use','Matched Boolean cascade evaluation.', ...
 'Seconds',sum(rows.BuildSeconds)+sum(rows.SelectionSeconds));
writejson(fullfile(c.OutputRoot,'development_summary.json'),r);
end
function r=benchmark(c)
pin(c);contractReport=contract(c);writejson(fullfile(c.OutputRoot,'contract.json'),contractReport);
A=readtable(fullfile(c.ComputationRoot,'data','derived','response_tables','S4','all_searches.csv'),TextType='string');
if isempty(c.CaseIndices),c.CaseIndices=sort(A.CaseIndex(A.Partition=="test"&A.Arm=="a11")).';end
methods=["BR-threshold","direct-witness-cascade","norm-cascade","poly-cascade"];
options=direction_default_direction_options(struct('InitialStepDeg',30,'AbsoluteTolerance',1e-5, ...
 'MaxIntervals',20000,'DecisionThreshold',c.Threshold));
source=sourcehash(c);cfg=struct('Options',options,'KernelMaxBoxes',c.KernelMaxBoxes, ...
 'KernelMaxDepth',c.KernelMaxDepth,'Selection','4 cardinal directions x 3 stations; one field');
rows=table();warmRows=table();
for i=1:numel(c.CaseIndices)
 ci=c.CaseIndices(i);file=fullfile(c.StatesRoot,sprintf('state_%02d.mat',ci));v=load(file,'h');h=v.h;
 inputHash=filehash(file);
 if c.Warmup
  warm=options;warm.MaxIntervals=64;
  for m=1:4,[q,t]=evaluate(h,methods(m),warm,c);warmRows=[warmRows;makerow(ci,0,m,methods(m),q,t)];end
 end
 for rep=1:c.Repetitions
  order=mod((0:3)+i+rep-2,4)+1;
  for pos=1:4
   m=order(pos);file=fullfile(c.OutputRoot,sprintf('case_%02d_rep_%d_method_%d.mat',ci,rep,m));
   signature=hashtext([source,inputHash,jsonencode(cfg),char(methods(m)),sprintf('/%d/%d',ci,rep)]);
   if c.Resume&&validcache(file,signature),v=load(file,'payload');row=v.payload.Row;
   else
    [q,t]=evaluate(h,methods(m),options,c);row=makerow(ci,rep,pos,methods(m),q,t);
    payload=struct('Row',row,'Result',q,'Time',t,'InputSHA256',inputHash,'SourceSignature',source,'Config',cfg);
    checkpoint(file,payload,signature);
   end
   rows=[rows;row];writetable(rows,fullfile(c.OutputRoot,'integration_timing_rows.csv'));
   fprintf('S2 INTEGRATION case %d rep %d %s %.5gs [%s]\n',ci,rep,methods(m),row.TotalSeconds,row.Decision);
  end
 end
 writetable(warmRows,fullfile(c.OutputRoot,'warmup_rows.csv'));
end
byCase=table();
for ci=c.CaseIndices
 b=rows(rows.CaseIndex==ci&rows.Method==methods(1),:);base=median(b.TotalSeconds);
 for m=2:4
  x=rows(rows.CaseIndex==ci&rows.Method==methods(m),:);
  match=true;
  for rep=1:c.Repetitions
   xb=x(x.Repetition==rep,:);bb=b(b.Repetition==rep,:);assert(height(xb)==1&&height(bb)==1);
   if bb.Decision~="unresolved",match=match&&(xb.Decision==bb.Decision);end
  end
  byCase=[byCase;table(ci,methods(m),base,median(x.TotalSeconds),median(x.TotalSeconds)/base, ...
   sum(x.EarlyReject),sum(x.Fallback),sum(x.Decision=="unresolved"),match, ...
   VariableNames={'CaseIndex','Method','BaselineMedianSeconds','CascadeMedianSeconds','CascadeOverBaseline', ...
   'EarlyRejectRepeats','FallbackRepeats','UnresolvedRepeats','ResolvedDecisionsMatch'})];
 end
end
writetable(byCase,fullfile(c.OutputRoot,'integration_case_summary.csv'));
assert(all(byCase.ResolvedDecisionsMatch),'baseline:IntegrationMismatch','Resolved Boolean decisions differ.');
summary=table();
for m=2:4
 x=byCase(byCase.Method==methods(m),:);
 summary=[summary;table(methods(m),median(x.CascadeOverBaseline),min(x.CascadeOverBaseline), ...
  max(x.CascadeOverBaseline),sum(x.EarlyRejectRepeats),sum(x.FallbackRepeats), ...
  sum(x.UnresolvedRepeats),all(x.ResolvedDecisionsMatch),VariableNames={'Method','MedianRatio','MinimumRatio', ...
  'MaximumRatio','EarlyRejectRepeats','FallbackRepeats','UnresolvedRepeats','DecisionsMatch'})];
end
writetable(summary,fullfile(c.OutputRoot,'integration_method_summary.csv'));
r=struct('Status','COMPLETE_BOOLEAN_SCOPE','States',numel(c.CaseIndices),'Repetitions',c.Repetitions, ...
 'Rows',height(rows),'SourceSignature',source,'AllResolvedDecisionsMatch',all(byCase.ResolvedDecisionsMatch), ...
 'TotalTimedSeconds',sum(rows.TotalSeconds),'Contract',contractReport, ...
 'H3FullDesignTargetStatus','NOT_ESTABLISHED_BY_THIS_NARROWER_EXPERIMENT');
writejson(fullfile(c.OutputRoot,'summary.json'),r);
end
function [q,t]=evaluate(h,method,opts,c)
total=tic;t=struct('SelectionSeconds',0,'KernelSeconds',0,'FallbackSeconds',0,'TotalSeconds',0);
q=struct('Decision',"unresolved",'EarlyReject',false,'Fallback',false,'Source',"", ...
 'Selected',struct,'KernelDecision',0,'KernelBoxes',0,'WitnessLower',-inf,'BaselineBoxes',0);
if method~="BR-threshold"
 timer=tic;[z,meta]=selectfield(h);t.SelectionSeconds=toc(timer);q.Selected=meta;
 timer=tic;
 if method=="direct-witness-cascade"
  domain=h1_transfer_domain(z.P,z.NE);
  if strcmp(domain.Status,'eligible')
   point=baseline_point(z,meta.Station,meta.ChartT,meta.ChartSigma,'J');q.WitnessLower=point.lo;
   if point.lo>opts.DecisionThreshold,q.KernelDecision=-1;end
  end
 else
  methodName='poly';if method=="norm-cascade",methodName='norm';end
  result=baseline_decide(z,opts.DecisionThreshold,struct('Method',methodName,'Target','J', ...
   'MaxBoxes',c.KernelMaxBoxes,'MaxDepth',c.KernelMaxDepth,'MaxSeconds',inf));
  q.KernelDecision=result.J.Decision;q.KernelBoxes=result.J.BoxesEvaluated;q.WitnessLower=result.J.Lower;
 end
 t.KernelSeconds=toc(timer);
 if q.KernelDecision==-1
  q.Decision="violation";q.EarlyReject=true;q.Source="rigorous_selected_field_witness";
  t.TotalSeconds=toc(total);return;
 end
end
timer=tic;cert=interaction_certify(h,opts,'BR');t.FallbackSeconds=toc(timer);
q.Fallback=method~="BR-threshold";q.BaselineBoxes=cert.IntervalEvaluations;
if cert.DecisionAccepted,q.Decision="pass";elseif cert.DecisionRejected,q.Decision="violation";end
q.Source="unchanged_BR_threshold";q.BaselineSummary=cert.Summary;t.TotalSeconds=toc(total);
end
function [z,meta]=selectfield(h)
best=-inf;column=1;ss=0;direction=1;
angles=[0,pi/2,pi,3*pi/2];ts=[0,1,0,1];sigmas=[1,1,-1,-1];
for i=1:4
 for s=[0,.5,1]
  [value,col]=member_point(h,angles(i),s);
  if value(2)>best,best=value(2);column=col(2);ss=s;direction=i;end
 end
end
e=h.ElementIndex(column);l=h.LoadCaseIndex(column);f=interaction_field(h,e,l);z=baseline_canonical_field(f);
z.AlphaNumerator=.88;z.AlphaDenominator=1;
meta=struct('Column',column,'ElementID',e,'LoadCase',l,'Station',ss, ...
 'Theta_deg',(direction-1)*90,'ChartT',ts(direction),'ChartSigma',sigmas(direction), ...
 'SampledValue',best,'ScoringPoints',12);
end
function r=makerow(ci,rep,pos,method,q,t)
e=NaN;l=NaN;if isfield(q.Selected,'ElementID'),e=q.Selected.ElementID;l=q.Selected.LoadCase;end
r=table(ci,rep,pos,method,t.TotalSeconds,t.SelectionSeconds,t.KernelSeconds,t.FallbackSeconds, ...
 q.Decision,q.EarlyReject,q.Fallback,q.Source,q.KernelDecision,q.KernelBoxes,q.BaselineBoxes, ...
 q.WitnessLower,e,l,VariableNames={'CaseIndex','Repetition','OrderPosition','Method','TotalSeconds', ...
 'SelectionSeconds','KernelSeconds','FallbackSeconds','Decision','EarlyReject','Fallback','CertificateSource', ...
 'KernelDecision','KernelBoxes','BaselineBoxes','WitnessLower','SelectedElement','SelectedLoad'});
end
function pin(c)
try,if ispc&&c.PinLogicalProcessor>=0,p=System.Diagnostics.Process.GetCurrentProcess();p.ProcessorAffinity=System.IntPtr(2^c.PinLogicalProcessor);end
catch ME,warning('baseline:Affinity','Affinity not pinned: %s',ME.message);end
end
function h=sourcehash(c)
files=[dir(fullfile(c.KernelRoot,'*.m'));dir([mfilename('fullpath') '.m']);dir(fullfile(c.InteractionRoot,'*.m')); ...
 dir(fullfile(c.ComputationRoot,'code','solver','**','*.m'));dir(fullfile(c.ComputationRoot,'code','matlab','h1_general','*.m'))];
names=strings(numel(files),1);values=names;
for i=1:numel(files),names(i)=string(files(i).name);values(i)=filehash(fullfile(files(i).folder,files(i).name));end
T=sortrows(table(names,values),{'names','values'});h=hashtext(strjoin(T.names+"="+T.values,newline));
end
function yes=validcache(file,signature)
yes=false;if ~isfile(file)||~isfile([file '.json']),return;end
v=jsondecode(fileread([file '.json']));yes=strcmp(v.Signature,signature)&&strcmp(v.SHA256,filehash(file));
end
function checkpoint(file,payload,signature)
temp=[file '.tmp'];save(temp,'payload','-v7');movefile(temp,file,'f');writejson([file '.json'],struct('Signature',signature,'SHA256',filehash(file)));
end
function writejson(file,value)
temp=[file '.tmp'];f=fopen(temp,'w','n','UTF-8');assert(f>=0);x=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(value,PrettyPrint=true));clear x;movefile(temp,file,'f');
end
function h=filehash(file)
f=fopen(file,'rb');assert(f>=0);x=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),b=fread(f,1024*1024,'*uint8');if ~isempty(b),md.update(b);end,end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function h=hashtext(txt)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(txt),'UTF-8'));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
