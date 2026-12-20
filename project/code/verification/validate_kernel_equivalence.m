function report=validate_kernel_equivalence(root)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
addpath(genpath(fullfile(root,'code')));addpath(fullfile(root,'vendor','computation','code','matlab','h1_general'));
out=fullfile(root,'validation','verification','kernel');if ~isfolder(out),mkdir(out);end
maxNumCompThreads(1);f=jsondecode(fileread(fullfile(root,'input','fields_unique.json')));
ids=unique(round(linspace(1,numel(f),12)));o=struct('Method','poly','MaxBoxes',2048,'MaxDepth',32);
profile clear;profile on;
for i=ids(1:3),baseline_decide(f(i),1.00000001,o);end
profile off;p=profile('info');save(fullfile(out,'baseline_profile.mat'),'p');
q=struct2table(p.FunctionTable);q=sortrows(q,'TotalTime','descend');writetable(q(:,{'FunctionName','NumCalls','TotalTime'}),fullfile(out,'baseline_profile.csv'));
clear continuous_poly
t=tic;continuous_decide(f(1),1.00000001,o);cold=toc(t);
t=tic;continuous_decide(f(1),1.00000001,o);warm=toc(t);
profile clear;profile on;
for i=ids(1:3),continuous_decide(f(i),1.00000001,o);end
profile off;p=profile('info');save(fullfile(out,'optimized_profile.mat'),'p');
q=struct2table(p.FunctionTable);q=sortrows(q,'TotalTime','descend');writetable(q(:,{'FunctionName','NumCalls','TotalTime'}),fullfile(out,'optimized_profile.csv'));
rows={};counts=0;
for i=ids
 for tau=[1.00000001,.999,1.05]
  for kind={'J','R'}
   for sigma=[1,-1]
    a=baseline_margin_polynomials(f(i),tau,kind{1},sigma);b=continuous_margin_polynomials(f(i),tau,kind{1},sigma);assert(isequaln(a,b));
    for name={'Raw','Guard','Compression','Tension'}
     n=name{1};
     for k=1:numel(a.(n))
      x=baseline_poly('bernstein',a.(n){k},[0,1,-1,1]);y=continuous_poly('bernstein',b.(n){k},[0,1,-1,1]);assert(isequaln(x,y));counts=counts+numel(x.lo);
      for dim=[1,2,1,2]
       x=baseline_poly('split',x,dim);y=continuous_poly('split',y,dim);assert(isequaln(x,y));x=x{1};y=y{1};counts=counts+numel(x.lo);
      end
     end
    end
   end
  end
  x=baseline_decide(f(i),tau,o);y=continuous_decide(f(i),tau,o);
  assert(isequaln(strip(x),strip(y)),'continuous:equivalence','Bitwise result mismatch.');
  rows{end+1}=struct('FieldIndex',i,'Threshold',tau,'OldSeconds',x.Seconds,'NewSeconds',y.Seconds,'JDecision',x.J.Decision,'RDecision',x.R.Decision,'BitwiseEquivalent',true);
 end
end
z=struct('P',zeros(2,3),'M0',[1,0,0;0,0,0],'M1',[1,0,0;0,0,0],'C',[-2,0,0;0,0,0],'Ar',1,'Br',1,'NE',10);
for i=1:5
 w=z;if i==2,w.P(:,1)=2;w.M0(:)=0;w.M1(:)=0;elseif i==3,w.P(:,1)=[-.2;.2];elseif i==4,w.P(:,1)=10;end
 opt=o;opt.MaxBoxes=16;opt.MaxDepth=4;opt.Witnesses=false;if i==5,opt.MaxBoxes=0;end
 x=baseline_decide(w,1,opt);y=continuous_decide(w,1,opt);assert(isequaln(strip(x),strip(y)));
end
rows=[rows{:}];writetable(struct2table(rows),fullfile(out,'preflight_equivalence.csv'));
report=struct('Passed',true,'FieldThresholdPairs',numel(rows),'CoefficientEnclosuresCompared',counts,'BoundaryChecks',5,'ColdCallSeconds',cold,'WarmCallSeconds',warm,'ColdMinusWarmSeconds',cold-warm,'MATLAB',version,'TimestampUTC',char(datetime('now','TimeZone','UTC')));
write_json(fullfile(out,'preflight_summary.json'),report);disp(report);
end
function x=strip(x)
x=rmfield(x,'Seconds');for kind={'J','R'},n=kind{1};x.(n)=rmfield(x.(n),{'Seconds','SetupSeconds'});end
end
function write_json(path,obj)
fid=fopen(path,'w','n','UTF-8');cleanup=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(obj,'PrettyPrint',true),'char');
end
