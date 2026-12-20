function summary=continuous_mechanism_direction_certificates(root)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
addpath(fullfile(root,'code','kernel'));addpath(fullfile(root,'vendor','computation','code','matlab','h1_general'));
out=fullfile(root,'results','continuous','mechanisms');T=readtable(fullfile(out,'factorial_interventions.csv'),'TextType','string');D=readtable(fullfile(out,'direction_contrasts.csv'),'TextType','string');
B=readtable(fullfile(root,'results','mechanisms','gain_base_grid_metrics.csv'),'TextType','string');
S=D(D.Amplitude==2&D.Amplification==1&D.CrossTerm==1&D.DirectionStrictControlSwitch,:);
protocol=struct('ProtocolName','continuous-fixed-amplitude-direction','RegistrationStatus','Select the two directions from the factorial contrasts before the continuous comparison.', ...
 'SourceSHA256',h1_sha256(fullfile(out,'factorial_interventions.csv')),'CodeSHA256',h1_sha256([mfilename('fullpath') '.m']), ...
 'Selection','All fields with strict directional sign change at lambda=2, amplification=1, crossTerm=1; select first minimum and first maximum J-R over all 13 angles. Certify both sides at alpha original and alpha=0.', ...
 'Cases',{cellstr(S.ID)},'ThresholdGap',1e-6,'RAbsoluteGap',1e-7);
writejson(fullfile(root,'config','continuous','mechanisms_direction_extension_protocol.json'),protocol);
cfg=struct('Predictor',struct('SpaceSegments',1,'TIntervalsPerChart',4),'Reference',struct('RMaxLeaves',20000,'JMaxLeaves',20000,'AbsoluteGap',1e-7,'RelativeGap',0));
maxNumCompThreads(1);rows={};
for i=1:height(S)
 q=T(T.ID==S.ID(i)&T.Amplitude==2&T.Amplification==1&T.CrossTerm==1,:);[~,a]=min(q.JminusRGrid);[~,b]=max(q.JminusRGrid);q=q([a,b],:);
 f=jsondecode(fileread(fullfile(root,'input','gain_control_fields',B.SourceFile(B.ID==S.ID(i)))));base=baseline_canonical_field(f);
 for amp=[1,0]
  z=base;z.AlphaNumerator=amp*base.AlphaNumerator;R=h1_enclose(z,cfg,'R',true,Inf,[]);assert(R.GapReached&&R.Gap<=1e-7);
  for side=1:2
   zz=z;phi=q.Rotation_deg(side);zz.C=2*[cosd(phi),-sind(phi);sind(phi),cosd(phi)]*z.C;
   lo=baseline_decide(zz,R.Lower-1e-6,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
   hi=baseline_decide(zz,R.Upper+1e-6,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
   relation="unresolved";if lo.J.Decision==1,relation="J<R";elseif hi.J.Decision==-1,relation="J>R";end
   row=struct('ID',S.ID(i),'Side',side,'Rotation_deg',phi,'Amplitude',2,'Amplification',amp,'RLower',R.Lower,'RUpper',R.Upper, ...
    'JCertifiedUpper',lo.J.Upper,'JStrictWitnessLower',hi.J.Lower,'BelowThreshold',R.Lower-1e-6,'AboveThreshold',R.Upper+1e-6, ...
    'BelowDecision',lo.J.Decision,'AboveDecision',hi.J.Decision,'CertifiedRelation',relation,'BelowBoxes',lo.J.BoxesEvaluated,'AboveBoxes',hi.J.BoxesEvaluated);
   rows{end+1}=row;
   save(fullfile(out,sprintf('direction_certificate_%02d_%d_%d.mat',i,amp,side)),'zz','R','lo','hi','protocol');
  end
 end
end
C=struct2table(vertcat(rows{:}));writetable(C,fullfile(out,'fixed_amplitude_direction_certificates.csv'));
summary=struct('Cases',height(S),'Certificates',height(C),'Below',sum(C.CertifiedRelation=="J<R"),'Above',sum(C.CertifiedRelation=="J>R"),'Unknown',sum(C.CertifiedRelation=="unresolved"),'GridSelectedAmplitude',2);
writejson(fullfile(out,'direction_certificate_summary.json'),summary);disp(C);
end
function writejson(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(data),'char');
end
