function report=kernel_resume_validate(root,checkpointRoot)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2,checkpointRoot=fullfile(root,'results','continuous','kernel','checkpoints');end
addpath(fullfile(root,'code','continuous'));addpath(fullfile(root,'vendor','computation','code','matlab','h1_general'));
protocolPath=fullfile(root,'config','continuous','kernel_registered_protocol.json');
report=struct('Passed',true,'CheckpointsChecked',0,'RowIdentitiesChecked',0);
if ~isfile(protocolPath)
 assert(~isfolder(checkpointRoot)||isempty(dir(fullfile(checkpointRoot,'*','field_*.mat'))),'continuous:resumeProtocol','Checkpoints require a registered protocol.');return;
end
p=jsondecode(fileread(protocolPath));fields=jsondecode(fileread(fullfile(root,'input','fields_unique.json')));
assert(strcmp(h1_sha256(fullfile(root,'input','fields_unique.json')),p.InputSHA256),'continuous:resumeInput','Input content differs from registration.');
files=dir(fullfile(checkpointRoot,'*','field_*.mat'));
for i=1:numel(files)
 [~,scenario]=fileparts(files(i).folder);id=regexp(files(i).name,'^field_([0-9]{4})\.mat$','tokens','once');assert(~isempty(id),'continuous:resumeFilename','Invalid checkpoint filename.');idx=str2double(id{1});
 assert(idx>=1&&idx<=numel(fields),'continuous:resumeIndex','Filename index outside input.');f=fields(idx);
 assert(any(strcmp(scenario,{'nominal','near','nominal_pilot','near_pilot'})),'continuous:resumeScenario','Unknown checkpoint scenario.');
 path=fullfile(files(i).folder,files(i).name);d=continuous_kernel_cache('read',path,p.Signature);
 assert(d.FieldIndex==idx&&strcmp(d.Scenario,scenario),'continuous:resumeIdentity','MAT+seal identity differs from requested filename/scenario: %s',path);
 assert(strcmp(d.CoefficientSHA256,f.CoefficientSHA256),'continuous:resumeCoefficient','Checkpoint coefficient identity differs from requested field.');
 tau=p.NominalThreshold;
 if startsWith(scenario,'near')
  ref=jsondecode(fileread(fullfile(root,'results','fields','near_boundary','reference',sprintf('field_%04d.json',idx))));
  assert(ref.FieldIndex==idx&&strcmp(ref.ID,f.ID));tau=ref.Threshold;
 end
 assert(isequal(d.Threshold,tau),'continuous:resumeThreshold','Checkpoint threshold differs from scenario definition.');
 assert(numel(d.Rows)==15&&isequal(size(d.Results),[3,5]),'continuous:resumeShape','Incomplete method/repetition block.');
 pairs=cell(1,15);
 for k=1:15
  r=d.Rows(k);
  assert(r.FieldIndex==idx&&strcmp(r.ID,f.ID)&&strcmp(r.CaseName,f.CaseName)&&strcmp(r.Scenario,scenario)&&isequal(r.Threshold,tau),'continuous:resumeRowIdentity','A checkpoint row differs from requested identity.');
  assert(any(strcmp(r.Method,p.Methods))&&any(r.Repeat==[1,2,3]),'continuous:resumeMethod','Method/repetition outside registered set.');
  pairs{k}=sprintf('%s/%d',r.Method,r.Repeat);
 end
 assert(numel(unique(pairs))==15,'continuous:resumeDuplicates','Duplicate method/repetition row.');
 report.CheckpointsChecked=report.CheckpointsChecked+1;report.RowIdentitiesChecked=report.RowIdentitiesChecked+15;
end
end
