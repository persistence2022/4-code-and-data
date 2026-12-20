function export_matlab_validation(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
vdir=fullfile(stageRoot,'validation');
addpath(fullfile(stageRoot,'code','kernel'));
addpath(fullfile(stageRoot,'vendor','computation','code','matlab','h1_general'));
sourceFiles=dir(fullfile(stageRoot,'code','kernel','*.m'));sourceHashes=cell(numel(sourceFiles),1);
for k=1:numel(sourceFiles),sourceHashes{k}=struct('File',sourceFiles(k).name,'SHA256',h1_sha256(fullfile(sourceFiles(k).folder,sourceFiles(k).name)));end
writejson(fullfile(vdir,'matlab_kernel_source_hashes.json'),sourceHashes);
source=fullfile(stageRoot,'vendor','computation','data','derived','h1_general','tower_1536.json');
zz=jsondecode(fileread(source));ids=unique([1:101:numel(zz),numel(zz)]);records={};
for idx=ids
 z=zz(idx);
 for sig=[-1,1]
  for kk={'J','R'}
   kind=kk{1};tau=1;packet=baseline_margin_polynomials(z,tau,kind,sig);
   r=struct('SourceIndex',idx,'ID',z.ID,'Sigma',sig,'Kind',kind,'Tau',tau,'Packet',packet,'Boxes',{{}},'SplitPaths',{{}},'Points',{{}});
   boxes=[0,1,-1,0;0,1,0,1;0.25,0.75,-0.75,-0.25;0.125,0.25,0.25,0.375];
   for bi=1:size(boxes,1)
    bc=struct('Box',boxes(bi,:),'Raw',{{}},'Guard',{{}},'Compression',{{}},'Tension',{{}});
    for key={'Raw','Guard','Compression','Tension'}
     name=key{1};for pi=1:numel(packet.(name)),bc.(name){pi}=baseline_poly('bernstein',packet.(name){pi},boxes(bi,:));end
    end
    r.Boxes{end+1}=bc;
   end
   bc=struct('Box',[0,1,-1,1],'Raw',{{}},'Guard',{{}},'Compression',{{}},'Tension',{{}});
   for key={'Raw','Guard','Compression','Tension'}
    name=key{1};for pi=1:numel(packet.(name)),bc.(name){pi}=baseline_poly('bernstein',packet.(name){pi},bc.Box);end
   end
   for depth=1:6
    dim=2;if strcmp(kind,'J')&&mod(depth,2)==0,dim=1;end
    side=1+mod(idx+depth,2);bi=2*dim-1;mid=(bc.Box(bi)+bc.Box(bi+1))/2;
    if side==1,bc.Box(bi+1)=mid;else,bc.Box(bi)=mid;end
    for key={'Raw','Guard','Compression','Tension'}
     name=key{1};for pi=1:numel(packet.(name)),halves=baseline_poly('split',bc.(name){pi},dim);bc.(name){pi}=halves{side};end
    end
    r.SplitPaths{end+1}=bc;
   end
   for st=[0,0;0.25,-0.5;0.5,0.5;0.75,-0.25;1,1].'
    q=baseline_point(z,st(1),st(2),sig,kind);r.Points{end+1}=struct('s',st(1),'t',st(2),'F',q);
   end
   records{end+1}=r;
  end
 end
end
writejson(fullfile(vdir,'matlab_kernel_outputs.json'),records);
fixture=jsondecode(fileread(fullfile(vdir,'interval_operation_inputs.json')));ir=cell(numel(fixture),1);
for i=1:numel(fixture)
 f=fixture(i);r=struct('id',f.id,'op',f.op,'a',f.a.','b',f.b.','result',[],'error','');
 try
  q=baseline_iv(f.op,struct('lo',f.a(1),'hi',f.a(2)),struct('lo',f.b(1),'hi',f.b(2)));
  r.result={finitevalue(q.lo),finitevalue(q.hi)};
 catch ME,r.error=[ME.identifier ': ' ME.message];end
 ir{i}=r;
end
writejson(fullfile(vdir,'matlab_interval_outputs.json'),ir);
fprintf('Independent replay exports: %d kernel records, %d arithmetic operations.\n',numel(records),numel(ir));
end
function x=finitevalue(x)
if isinf(x),if x>0,x='Inf';else,x='-Inf';end,end
end
function writejson(p,d)
fid=fopen(p,'w','n','UTF-8');assert(fid>=0);cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(d),'char');
end
