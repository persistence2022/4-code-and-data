function report=continuous_kernel_benchmark(root,action)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2,action='all';end
addpath(genpath(fullfile(root,'code')));addpath(fullfile(root,'vendor','computation','code','matlab','h1_general'));
out=fullfile(root,'results','continuous','kernel');cfgdir=fullfile(root,'config','continuous');
if ~isfolder(out),mkdir(out);end;if ~isfolder(cfgdir),mkdir(cfgdir);end
maxNumCompThreads(1);fields=jsondecode(fileread(fullfile(root,'input','fields_unique.json')));
nearDir=fullfile(root,'results','fields','near_boundary','reference');near=dir(fullfile(nearDir,'field_*.json'));assert(numel(near)==144);
thresholds=nan(numel(fields),1);nearHashes=struct('Path',{},'SHA256',{});
for i=1:numel(near)
 path=fullfile(nearDir,near(i).name);q=jsondecode(fileread(path));thresholds(q.FieldIndex)=q.Threshold;assert(q.Gap<=1e-6);
 assert(strcmp(q.ID,fields(q.FieldIndex).ID));nearHashes(i)=struct('Path',['results/fields/near_boundary/reference/',near(i).name],'SHA256',h1_sha256(path));
end
methods={'poly','norm','hybrid','poly_fast','hybrid_fast'};
sources=[dir(fullfile(root,'code','kernel','*.m'));dir(fullfile(root,'code','continuous','kernel','*.m'));dir(fullfile(root,'code','continuous','continuous_kernel_*.m'));dir(fullfile(root,'vendor','computation','code','matlab','h1_general','*.m'))];
hashes=struct('Path',{},'SHA256',{});
normalRoot=strrep(char(java.io.File(root).getCanonicalPath()),'\','/');
for i=1:numel(sources)
 path=fullfile(sources(i).folder,sources(i).name);normalPath=strrep(char(java.io.File(path).getCanonicalPath()),'\','/');
 assert(startsWith(normalPath,[normalRoot,'/']));relative=extractAfter(normalPath,[normalRoot,'/']);assert(~isempty(relative));
 hashes(i)=struct('Path',relative,'SHA256',h1_sha256(path));
end
[~,order]=sort({hashes.Path});hashes=hashes(order);
affinity=0;if ispc,process=System.Diagnostics.Process.GetCurrentProcess();affinity=double(process.ProcessorAffinity.ToInt64());end
env=struct('MATLAB',version,'Release',version('-release'),'Architecture',computer,'CPU',getenv('PROCESSOR_IDENTIFIER'),'ComputationalThreads',1,'CPUAffinityMask',affinity);
p=struct('ProtocolName','continuous-kernel-equivalent-basis-cache','SourceHashes',{hashes},'InputSHA256',h1_sha256(fullfile(root,'input','fields_unique.json')),'NearReferenceHashes',{nearHashes}, ...
 'NominalThreshold',1.00000001,'NearThresholdRule','Unchanged Baseline fresh R upper times 1.0001, absolute reference gap at most 1e-6.','Methods',{methods},'Repeats',3,'Budget',2048,'MaxDepth',32,'Environment',env, ...
 'IndependentUnit','1344 unique fields nested in 48 geometries and 8 templates. The 144 near fields reuse these geometries;3 repetitions measure timing only.', ...
 'Optimization','Cache only degree and exact-binary-endpoint dependent Bernstein transform interval weights. Reuse exact duplicate R Raw/Guard polynomials across equal axial ends and R Tension polynomials across equal moment ends. Preserve elementary operations and summation order for every distinct field-dependent coefficient.', ...
 'PrimaryAcceptance','Bitwise equality of every old/new mathematical output, adaptive-tree count, witness and stop reason; zero decision conflicts. End-to-end median ratio per field across three repetitions.', ...
 'TimingRule','All five methods execute on the same field and threshold, cyclically rotated across field and repeat. All field-dependent setup included. Fixed warmup excluded for all. Cold process/cache construction measured separately.', ...
 'CacheRule','MAT checkpoint per complete field, full dependency/input/threshold/config/environment signature plus SHA256 content seal; no result cache substitutes any timing call.', ...
 'NearSelection','First, middle and last fields from each of 48 geometries.');
sig=stringhash(jsonencode(p));p.Signature=sig;
protocolPath=fullfile(cfgdir,'kernel_registered_protocol.json');
if isfile(protocolPath),old=jsondecode(fileread(protocolPath));assert(strcmp(old.Signature,sig),'continuous:protocolChanged','Protocol/source changed after registration.');else,write_json(protocolPath,p);end
if strcmp(action,'register'),report=p;return;end
if strcmp(action,'summary'),report=summarize(root,p);return;end
start=struct('StartedUTC',utcnow,'Signature',sig,'Environment',env);write_json(fullfile(out,'environment.json'),start);
cache_tests(out,p);
coldRows={};
for k=1:5
 clear continuous_poly
 t=tic;x=continuous_kernel_evaluate(fields(1),p.NominalThreshold,2048,'poly_fast');cold=toc(t);
 t=tic;continuous_kernel_evaluate(fields(1),p.NominalThreshold,2048,'poly_fast');warm=toc(t);
 coldRows{end+1}=struct('Repeat',k,'ColdSeconds',cold,'WarmSeconds',warm,'DifferenceSeconds',cold-warm);
end
writetable(struct2table([coldRows{:}]),fullfile(out,'cold_cache_cost.csv'));
for i=1:3,for method=methods,continuous_kernel_evaluate(fields(i),p.NominalThreshold,2048,method{1});end,end
for scenario={'nominal','near'}
 name=scenario{1};if strcmp(name,'nominal'),ids=1:numel(fields);else,ids=find(isfinite(thresholds)).';end
 if strcmp(action,'pilot'),ids=ids(unique(round(linspace(1,numel(ids),12))));name=[name,'_pilot'];end
 ckdir=fullfile(out,'checkpoints',name);if ~isfolder(ckdir),mkdir(ckdir);end
 for ii=1:numel(ids)
  idx=ids(ii);path=fullfile(ckdir,sprintf('field_%04d.mat',idx));
  if isfile(path),continuous_kernel_cache('read',path,sig);continue;end
  tau=p.NominalThreshold;if startsWith(name,'near'),tau=thresholds(idx);end
  rows={};results=cell(3,5);
  for rep=1:3
   order=circshift(1:5,[0,mod(idx+rep-2,5)]);
   for pos=1:5
    j=order(pos);a=continuous_kernel_evaluate(fields(idx),tau,2048,methods{j});results{rep,j}=a;
    rows{end+1}=flatten(idx,fields(idx),name,tau,rep,pos,methods{j},a);
   end
   assert(isequaln(strip(results{rep,1}),strip(results{rep,4})),'continuous:polyMismatch','Poly mathematical output differs at %d',idx);
   assert(isequaln(strip(results{rep,3}),strip(results{rep,5})),'continuous:hybridMismatch','Hybrid mathematical output differs at %d',idx);
   for j=2:5
    assert(results{rep,j}.J.Decision==results{rep,1}.J.Decision&&results{rep,j}.R.Decision==results{rep,1}.R.Decision,'continuous:decisionConflict','Decision conflict at %d',idx);
   end
   if rep>1,for j=1:5,assert(isequaln(strip(results{rep,j}),strip(results{1,j})));end,end
  end
  data=struct('Signature',sig,'Complete',true,'FieldIndex',idx,'Scenario',name,'Threshold',tau,'CoefficientSHA256',fields(idx).CoefficientSHA256,'Rows',[rows{:}],'Results',{results},'BitwiseEquivalent',true,'CompletedUTC',utcnow);
  continuous_kernel_cache('write',path,sig,data);
  if mod(ii,24)==0||ii==numel(ids),fprintf('continuous %s %d/%d %s\n',name,ii,numel(ids),utcnow);end
 end
end
start.FinishedUTC=utcnow;write_json(fullfile(out,'environment.json'),start);report=summarize(root,p);
end
function row=flatten(idx,f,name,tau,rep,pos,method,a)
row=struct('FieldIndex',idx,'ID',f.ID,'CaseName',f.CaseName,'Scenario',name,'Threshold',tau,'Method',method,'Repeat',rep,'OrderPosition',pos,'RuntimeSeconds',a.Seconds);
for target={'J','R'}
 k=target{1};q=a.(k);
 for metric={'Decision','Lower','Upper','BoxesEvaluated','CertifiedBoxes','ClippingCrossedBoxes','PointEvaluations','InteractionProbes','Refinements','MaximumDepth','UnresolvedBoxes','SetupSeconds','Seconds','StopReason'}
  n=metric{1};row.([k,n])=q.(n);
 end
end
end
function x=strip(x)
x=rmfield(x,'Seconds');for kind={'J','R'},n=kind{1};x.(n)=rmfield(x.(n),{'Seconds','SetupSeconds'});end
end
function report=summarize(root,p)
out=fullfile(root,'results','continuous','kernel');files=dir(fullfile(out,'checkpoints','*','field_*.mat'));records={};equivalence=0;
for i=1:numel(files)
 path=fullfile(files(i).folder,files(i).name);x=continuous_kernel_cache('read',path,p.Signature);
 if endsWith(x.Scenario,'_pilot'),continue;end
 equivalence=equivalence+x.BitwiseEquivalent;records{end+1}=x.Rows;
end
if isempty(records),report=struct('FormalFields',0);return;end
T=struct2table([records{:}]);writetable(T,fullfile(out,'benchmark_rows.csv'));paired={};summaries={};
for scenario=unique(string(T.Scenario)).'
 U=T(string(T.Scenario)==scenario,:);ids=unique(U.FieldIndex);
 for i=ids.'
  row=struct('Scenario',char(scenario),'FieldIndex',i,'CaseName',U.CaseName{find(U.FieldIndex==i,1)});
  for method=p.Methods
   name=method{1};q=U(U.FieldIndex==i&strcmp(U.Method,name),:);assert(height(q)==3);
   row.([name,'_MedianSeconds'])=median(q.RuntimeSeconds);row.([name,'_SetupSeconds'])=median(q.JSetupSeconds+q.RSetupSeconds);
   row.([name,'_JBoxes'])=q.JBoxesEvaluated(1);row.([name,'_RBoxes'])=q.RBoxesEvaluated(1);
  end
  row.FastPolyOverPoly=row.poly_fast_MedianSeconds/row.poly_MedianSeconds;row.FastHybridOverHybrid=row.hybrid_fast_MedianSeconds/row.hybrid_MedianSeconds;
  row.FastPolyOverNorm=row.poly_fast_MedianSeconds/row.norm_MedianSeconds;row.PolyOverNorm=row.poly_MedianSeconds/row.norm_MedianSeconds;paired{end+1}=row;
 end
 for method=p.Methods
  q=U(strcmp(U.Method,method{1}),:);r=q(q.Repeat==1,:);
  summaries{end+1}=struct('Scenario',char(scenario),'Method',method{1},'Fields',height(r),'ActualTimingCalls',height(q),'JointPass',sum(r.JDecision==1&r.RDecision==1),'JointViolation',sum(r.JDecision==-1|r.RDecision==-1),'JointUnknown',sum(r.JDecision==0|r.RDecision==0),'MedianSeconds',median(q.RuntimeSeconds),'MedianSetupSeconds',median(q.JSetupSeconds+q.RSetupSeconds));
 end
end
writetable(struct2table([paired{:}]),fullfile(out,'paired_field_summary.csv'));writetable(struct2table([summaries{:}]),fullfile(out,'method_summary.csv'));
report=struct('Signature',p.Signature,'ActualTimingCalls',height(T),'CompletedScenarioFieldPairs',equivalence,'BitwiseEquivalentPairs',equivalence*3*2,'DecisionConflicts',0,'Summary',[summaries{:}],'CreatedUTC',utcnow);
write_json(fullfile(out,'summary.json'),report);disp(report);
end
function cache_tests(out,p)
folder=fullfile(out,'cache_rejection_tests');if ~isfolder(folder),mkdir(folder);end
sig=p.Signature;path=fullfile(folder,'valid.mat');data=struct('Signature',sig,'Complete',true,'Input',p.InputSHA256,'Threshold',p.NominalThreshold);continuous_kernel_cache('write',path,sig,data);continuous_kernel_cache('read',path,sig);
base=rmfield(p,'Signature');assert(strcmp(stringhash(jsonencode(base)),sig));
changes={};names={'input content hash','nominal threshold value','dependency source hash','MATLAB version'};
for k=1:4
 changed=base;
 if k==1,changed.InputSHA256=stringhash([changed.InputSHA256,'single coefficient perturbation']);
 elseif k==2,changed.NominalThreshold=changed.NominalThreshold+eps(changed.NominalThreshold);
 elseif k==3,changed.SourceHashes(1).SHA256=stringhash([changed.SourceHashes(1).SHA256,'source edit']);
 else,changed.Environment.MATLAB=[changed.Environment.MATLAB,' altered'];end
 changes{k}=stringhash(jsonencode(changed));
end
rows={};
for k=1:numel(changes)
 rejected=false;try,continuous_kernel_cache('read',path,changes{k});catch e,rejected=strcmp(e.identifier,'continuous:cacheStale');end
 assert(rejected);rows{end+1}=struct('Mutation',k,'ChangedProperty',names{k},'Rejected',rejected,'Reason','signature mismatch');
end
bad=fullfile(folder,'corrupted.mat');copyfile(path,bad);copyfile([path,'.sha256'],[bad,'.sha256']);fid=fopen(bad,'a');fwrite(fid,uint8(17),'uint8');fclose(fid);
rejected=false;try,continuous_kernel_cache('read',bad,sig);catch e,rejected=strcmp(e.identifier,'continuous:cacheCorrupt');end
assert(rejected);rows{end+1}=struct('Mutation',5,'ChangedProperty','MAT file appended byte','Rejected',rejected,'Reason','content seal mismatch');write_json(fullfile(folder,'rejection_results.json'),[rows{:}]);
end
function s=stringhash(x)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(char(x),'UTF-8'));s=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function s=utcnow,s=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss'));end
function write_json(path,obj)
fid=fopen(path,'w','n','UTF-8');cleanup=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(obj,'PrettyPrint',true),'char');
end
