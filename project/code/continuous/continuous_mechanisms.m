function summary=continuous_mechanisms(root,mode)
if nargin<1,root=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2,mode='all';end
addpath(fullfile(root,'code','kernel'));addpath(fullfile(root,'vendor','computation','code','matlab','h1_general'));
out=fullfile(root,'results','continuous','mechanisms');reg=fullfile(root,'config','continuous');
if ~isfolder(out),mkdir(out);end;if ~isfolder(reg),mkdir(reg);end
B=readtable(fullfile(root,'results','mechanisms','gain_base_grid_metrics.csv'),'TextType','string');
old=readtable(fullfile(root,'results','mechanisms','gain_rotation_amplitude_grid.csv'),'TextType','string');
protocol=struct('ProtocolName','direction_amplitude_factorial','CodeSHA256',h1_sha256([mfilename('fullpath') '.m']), ...
 'InputManifestSHA256',h1_sha256(fullfile(root,'results','mechanisms','gain_base_grid_metrics.csv')), ...
 'AnglesDegrees',0:15:180,'Amplitudes',[0,.25,.5,.75,1,1.5,2,2.5,3], ...
 'Amplification',[0,1],'CrossTerm',[0,1],'Grid',[181,65], ...
 'IndependentUnits','48 geometries nested in 8 templates; 29 selected member fields from 20 design states supply paired contrasts.', ...
 'SelectionRule','All 29 original control fields; certify every field with original seven-angle seven-amplitude min(J-R)<-1e-6 and max(J-R)>1e-6. Select deterministic first min and first max from the fixed source table.', ...
 'PrimaryContrasts','At fixed amplitude, direction range; same contrast with amplification disabled; same contrast after removing 2 a dot v. Compare J at the global contact with J at the original lambda=1 phi=0 contact.', ...
 'DecisionRule','J<R if baseline_decide J at Rlower-1e-6 passes; J>R if J at Rupper+1e-6 has a strict interval witness. R is freshly enclosed to absolute gap <=1e-7. Other results remain unknown.', ...
 'AblationDefinition','Amplification=0 sets alpha=0 while retaining P/Ar. CrossTerm=0 uses sqrt(norm(a)^2+norm(v)^2), a diagnostic change to the interaction.', ...
 'RInvariant','P,M0,M1,Ar,Br,NE are unchanged under rotation and amplitude interventions; R is invariant separately at each amplification setting.', ...
 'SecondaryPaths','For every selected field use angles 0,90,180 degrees and amplitudes 0:.05:3; repeat coarse/fine grids for original selected extrema.', ...
 'Statistics','Paired deterministic contrasts and ranges.');
protocol.InputHashes=cell(height(B),2);for i=1:height(B),protocol.InputHashes{i,1}=char(B.SourceFile(i));protocol.InputHashes{i,2}=h1_sha256(fullfile(root,'input','gain_control_fields',B.SourceFile(i)));end
protocol.DeciderSHA256=h1_sha256(fullfile(root,'code','kernel','baseline_decide.m'));protocol.BaselineSHA256=h1_sha256(fullfile(root,'vendor','computation','code','matlab','h1_general','h1_enclose.m'));
md=java.security.MessageDigest.getInstance('SHA-256');md.update(uint8(jsonencode(protocol)));signature=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
protocol.Signature=signature;rp=fullfile(reg,'mechanisms_registered_protocol.json');
if isfile(rp),previous=jsondecode(fileread(rp));assert(strcmp(previous.Signature,signature),'continuous:staleMechanisms','Protocol/code/input changed: archive outputs before restarting.');else,writejson(rp,protocol);end
if strcmp(mode,'register'),summary=protocol;return;end
maxNumCompThreads(1);start=tic;rows={};contrastRows={};pathRows={};checkRows={};certRows={};selected={};
theta=linspace(0,360,181);s=linspace(0,1,65).';
cfg=struct('Predictor',struct('SpaceSegments',1,'TIntervalsPerChart',4),'Reference',struct('RMaxLeaves',20000,'JMaxLeaves',20000,'AbsoluteGap',1e-7,'RelativeGap',0));
for i=1:height(B)
 f=jsondecode(fileread(fullfile(root,'input','gain_control_fields',B.SourceFile(i))));z=baseline_canonical_field(f);id=B.ID(i);g=cachegrid(z,theta,s);
 [base,baseidx]=metric(g,z,0,1,1,1,[]);fixed=baseidx;
 for amp=protocol.Amplification
  for cross=protocol.CrossTerm
   for lam=protocol.Amplitudes
    rr={};
    for phi=protocol.AnglesDegrees
     [r,~]=metric(g,z,phi,lam,amp,cross,fixed);r.ID=id;r.CaseIndex=B.CaseIndex(i);r.Arm=B.Arm(i);rows{end+1}=r;rr{end+1}=r;
    end
    v=vertcat(rr{:});q=struct('ID',id,'CaseIndex',B.CaseIndex(i),'Arm',B.Arm(i),'Amplitude',lam,'Amplification',amp,'CrossTerm',cross, ...
     'DirectionRangeJ',max([v.JGrid])-min([v.JGrid]),'DirectionRangeR',max([v.RGrid])-min([v.RGrid]),'MinJminusR',min([v.JminusRGrid]),'MaxJminusR',max([v.JminusRGrid]), ...
     'MaximumContactMigrationGain',max([v.ContactMigrationGain]),'DirectionStrictControlSwitch',min([v.JminusRGrid])< -1e-6&&max([v.JminusRGrid])>1e-6);
    contrastRows{end+1}=q;
   end
  end
 end
 source=old(old.ID==id,:);[low,ilow]=min(source.JminusRGrid);[high,ihigh]=max(source.JminusRGrid);
 if low< -1e-6&&high>1e-6
  selected{end+1}=char(id);
  for phi=[0,90,180]
   for lam=0:.05:3
    [r,~]=metric(g,z,phi,lam,1,1,fixed);r.ID=id;pathRows{end+1}=r;
   end
  end
  extrema=source([ilow,ihigh],:);
  for amp=[1,0]
   za=z;za.AlphaNumerator=amp*z.AlphaNumerator;R=h1_enclose(za,cfg,'R',true,Inf,[]);assert(R.GapReached&&R.Gap<=1e-7);
   for side=1:2
    phi=extrema.Rotation_deg(side);lam=extrema.Amplitude(side);zz=za;zz.C=lam*[cosd(phi),-sind(phi);sind(phi),cosd(phi)]*za.C;
    lo=baseline_decide(zz,R.Lower-1e-6,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
    hi=baseline_decide(zz,R.Upper+1e-6,struct('Method','norm','Target','J','MaxBoxes',32768,'MaxDepth',48));
    direction="unresolved";if lo.J.Decision==1,direction="J<R";elseif hi.J.Decision==-1,direction="J>R";end
    c=struct('ID',id,'Side',side,'Rotation_deg',phi,'Amplitude',lam,'Amplification',amp,'RLower',R.Lower,'RUpper',R.Upper,'RGap',R.Gap, ...
     'BelowThreshold',R.Lower-1e-6,'AboveThreshold',R.Upper+1e-6,'BelowDecision',lo.J.Decision,'AboveDecision',hi.J.Decision, ...
     'CertifiedRelation',direction,'JStrictWitnessLower',hi.J.Lower,'JCertifiedUpper',lo.J.Upper,'BelowBoxes',lo.J.BoxesEvaluated,'AboveBoxes',hi.J.BoxesEvaluated);
    certRows{end+1}=c;
    save(fullfile(out,sprintf('certificate_%02d_%d_%d.mat',i,amp,side)),'zz','R','lo','hi','protocol');
    if amp==1
     for level=1:3
      ns=[65,129,257];na=[181,361,721];gg=cachegrid(z,linspace(0,360,na(level)),linspace(0,1,ns(level)).');
      [r,~]=metric(gg,z,phi,lam,1,1,[]);r.ID=id;r.Side=side;r.Level=level;r.NTheta=na(level);r.NStation=ns(level);checkRows{end+1}=r;
     end
    end
   end
  end
 end
 fprintf('Continuous mechanism: %d/%d %s, elapsed %.1f s\n',i,height(B),id,toc(start));
end
F=struct2table(vertcat(rows{:}));D=struct2table(vertcat(contrastRows{:}));T=struct2table(vertcat(pathRows{:}));C=struct2table(vertcat(certRows{:}));G=struct2table(vertcat(checkRows{:}));
Fout=F;
for j=1:width(F)
 values=F{:,j};
 if isa(values,'double'),Fout.(F.Properties.VariableNames{j})=compose('%.17g',values);end
end
writetable(Fout,fullfile(out,'factorial_interventions.csv'));writetable(D,fullfile(out,'direction_contrasts.csv'));writetable(T,fullfile(out,'contact_paths.csv'));writetable(C,fullfile(out,'certified_control_switches.csv'));writetable(G,fullfile(out,'selected_grid_convergence.csv'));
v=D(D.Amplitude==1&D.Amplification==1&D.CrossTerm==1,:);v2=D(D.Amplitude==2&D.Amplification==1&D.CrossTerm==1,:);n=D(D.CrossTerm==0,:);a=D(D.Amplification==0&D.CrossTerm==1&D.Amplitude==1,:);
summary=struct('Signature',signature,'Fields',height(B),'FactorialRows',height(F),'ContrastRows',height(D),'PathRows',height(T),'CertificateRows',height(C),'SelectedFields',{selected}, ...
 'BaselineAmplitudeDirectionSwitches',sum(v.DirectionStrictControlSwitch),'DoubleAmplitudeDirectionSwitches',sum(v2.DirectionStrictControlSwitch), ...
 'MaximumBaselineAmplitudeDirectionRange',max(v.DirectionRangeJ),'MaximumDoubleAmplitudeDirectionRange',max(v2.DirectionRangeJ), ...
 'MaximumDirectionRangeWithoutCrossTerm',max(n.DirectionRangeJ),'MaximumBaselineDirectionRangeWithoutAmplification',max(a.DirectionRangeJ), ...
 'MaximumRDirectionRange',max(D.DirectionRangeR),'MaximumRelativeCNormDrift',max(F.RelativeCNormDrift),'MaximumContactMigrationGain',max(F.ContactMigrationGain), ...
 'ContinuousBelowCount',sum(C.CertifiedRelation=="J<R"),'ContinuousAboveCount',sum(C.CertifiedRelation=="J>R"),'ContinuousUnknownCount',sum(C.CertifiedRelation=="unresolved"), ...
 'UnitSemantics','P,Ar,NE: N; M0,M1,C,Br: N mm; s,lambda,alpha P,F: dimensionless; alpha: 1/N.', ...
 'EvidenceSemantics','Factorial/path/grid values are descriptive deterministic grid maxima. CertifiedRelation derives only from directed continuous-domain computations. CrossTerm=0 is a mathematical decomposition diagnostic.', ...
 'ElapsedSeconds',toc(start));
writejson(fullfile(out,'summary.json'),summary);save(fullfile(out,'mechanism_continuous_native.mat'),'F','D','T','C','G','protocol','summary');
assert(summary.MaximumRDirectionRange==0);assert(summary.MaximumDirectionRangeWithoutCrossTerm<1e-12);assert(summary.MaximumRelativeCNormDrift<1e-12);
fprintf('Continuous mechanism complete: %d factorial rows, %d certificates; %.1f s.\n',height(F),height(C),toc(start));
end
function g=cachegrid(z,theta,s)
H=[ones(size(theta));cosd(theta);sind(theta)];pe=z.P*H;A=z.M0*H;B=z.M1*H;C=z.C*H;
g=struct('theta',theta,'s',s,'p',max((1-s)*pe(1,:)+s*pe(2,:),0),'ax',(1-s)*A(1,:)+s*B(1,:),'ay',(1-s)*A(2,:)+s*B(2,:), ...
 'vx',4*s.*(1-s)*C(1,:),'vy',4*s.*(1-s)*C(2,:),'pe',max(max(pe,[],1),0),'be',max(hypot(A(1,:),A(2,:)),hypot(B(1,:),B(2,:))));
g.V=hypot(g.vx,g.vy);g.A2=g.ax.^2+g.ay.^2;
end
function [r,idx]=metric(g,z,phi,lam,amp,cross,fixed)
x=lam*(cosd(phi)*g.vx-sind(phi)*g.vy);y=lam*(sind(phi)*g.vx+cosd(phi)*g.vy);v2=x.^2+y.^2;b=g.ax.*x+g.ay.*y;
den=z.Br*(1-amp*(z.AlphaNumerator/z.AlphaDenominator)*g.p/z.NE);
if cross==1,mag=hypot(g.ax+x,g.ay+y);else,mag=sqrt(g.A2+v2);end
F=g.p/z.Ar+mag./den;[J,idx]=max(F,[],'all');[is,it]=ind2sub(size(F),idx);
R=max(g.pe/z.Ar+g.be./(z.Br*(1-amp*(z.AlphaNumerator/z.AlphaDenominator)*g.pe/z.NE)));
if isempty(fixed),fixed=idx;end
reference=lam*g.V;drift=max(abs(hypot(x,y)-reference),[],'all')/max(max(reference,[],'all'),realmin);
r=struct('Rotation_deg',phi,'Amplitude',lam,'Amplification',amp,'CrossTerm',cross,'JGrid',J,'RGrid',R,'JminusRGrid',J-R, ...
 'JStation',g.s(is),'JTheta_deg',g.theta(it),'FixedContactJ',F(fixed),'ContactMigrationGain',J-F(fixed),'RelativeCNormDrift',drift, ...
 'AxialAtContact',g.p(idx)/z.Ar,'BendingAtContact',mag(idx)/den(idx),'AmplificationAtContact',z.Br/den(idx), ...
 'DotTermAtContact',2*b(idx),'SquaredNormAtContact',g.A2(idx)+v2(idx)+2*cross*b(idx));
end
function writejson(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(data),'char');
end
