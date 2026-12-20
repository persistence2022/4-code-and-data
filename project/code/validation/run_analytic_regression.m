function run_analytic_regression(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
addpath(fullfile(stageRoot,'code','kernel'));
addpath(fullfile(stageRoot,'vendor','computation','code','matlab','h1_general'));
base=struct('P',zeros(2,3),'M0',zeros(2,3),'M1',zeros(2,3),'C',zeros(2,3),'Ar',1,'Br',1,'NE',2,'AlphaNumerator',22,'AlphaDenominator',25);
cases={};
z=base;z.M0(1,1)=0.5;z.M1=z.M0;
cases{end+1}=fixture('constant_feasible',z,1,[1,1],'J=R=0.5');
cases{end+1}=fixture('constant_infeasible',z,0.25,[-1,-1],'J=R=0.5');
z=base;z.NE=100;z.P(:,1)=[0.5;0];z.M1(1,1)=0.5;
cases{end+1}=fixture('endpoint_mixing',z,0.9,[1,-1],'J<=0.5/(1-0.0044)<0.9; R=0.5+0.5/(1-0.0044)>0.9');
z=base;z.M0(1,1)=0.5;z.M1=z.M0;z.C(1,1)=0.5;
cases{end+1}=fixture('positive_curvature',z,0.9,[-1,1],'J=1; R=0.5');
cases{end+1}=fixture('positive_curvature_safe',z,1.1,[1,1],'J=1; R=0.5');
z=base;z.M0(1,1)=1;z.M1=z.M0;z.C(1,1)=-1.5;
cases{end+1}=fixture('plateau_before_exit',z,1.01,[1,1],'J=R=1; equality plateau includes lambda=1.5');
z.C(1,1)=-2.1;cases{end+1}=fixture('plateau_after_exit',z,1.01,[-1,1],'J=1.1; R=1');
z=base;z.P(:,1)=0.8;
cases{end+1}=fixture('negative_squaring_guard',z,0.5,[-1,-1],'F=0.8>0.5 despite positive squared margin');
z=base;z.P(:,1)=[-0.4;0.4];z.M0(1,1)=0.2;z.M1=z.M0;
cases{end+1}=fixture('axial_clipping_pass',z,0.8,[1,1],'F<=0.4+0.2/(1-0.176)<0.8');
cases{end+1}=fixture('axial_clipping_fail',z,0.1,[-1,-1],'F>=0.2>0.1');
z=base;z.P(:,1)=2;
cases{end+1}=fixture('axial_domain_boundary',z,1,[0,0],'Pmax=NE: model-domain rejection');
z=base;cases{end+1}=fixture('negative_threshold',z,-0.1,[-1,-1],'F=0>-0.1');
z=base;z.NE=100;z.P(:,1:2)=[0.3,0.3;0.3,0.3];z.M0(1,1:2)=[0.3,-0.3];z.M1=z.M0;
cases{end+1}=fixture('same_angle_coupling',z,0.8,[1,1],'At a common angle P+B=0.6; F<=0.6/(1-0.00528)<0.8, whereas separate angle maxima sum to1.2');
rows={};fails=0;
for i=1:numel(cases)
 c=cases{i};
 for method={'poly','norm'}
  opt=struct('Method',method{1},'Target','both','MaxBoxes',4096,'MaxDepth',24);
  q=baseline_decide(c.Field,c.Threshold,opt);actual=[q.J.Decision,q.R.Decision];ok=isequal(actual,c.Expected);fails=fails+~ok;
  rows{end+1}=struct('Name',c.Name,'Method',method{1},'Threshold',c.Threshold,'Expected',c.Expected,'Actual',actual,'Passed',ok,'Proof',c.Proof,'Result',q);
 end
end
record=struct('Date','2026-10-11','Cases',numel(cases),'MethodRuns',numel(rows),'Failures',fails,'Passed',fails==0,'Rows',{rows});
fid=fopen(fullfile(stageRoot,'validation','analytic_matlab_regression.json'),'w','n','UTF-8');cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(record),'char');
fprintf('Analytic regression: %d cases x2 methods; %d failures.\n',numel(cases),fails);
assert(fails==0,'baseline:analyticValidation','Analytic regression failure.');
end
function c=fixture(name,z,tau,expected,proof)
c=struct('Name',name,'Field',z,'Threshold',tau,'Expected',expected,'Proof',proof);
end
