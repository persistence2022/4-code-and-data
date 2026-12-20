function summary=baseline_mechanisms(stageRoot,mode)
if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2,mode='full';end
addpath(fullfile(stageRoot,'code','kernel'));
addpath(fullfile(stageRoot,'vendor','computation','code','matlab','h1_general'));
outdir=fullfile(stageRoot,'results','mechanisms');if strcmp(mode,'smoke'),outdir=fullfile(outdir,'smoke');end
if ~isfolder(outdir),mkdir(outdir);end
started=tic;theta=linspace(0,360,181);stations=linspace(0,1,65).';
rotations=[0,30,60,90,120,150,180];amplitudes=[0,0.25,0.5,0.75,1,1.5,2];perturbations=[0.99,1,1.01];
source=fullfile(stageRoot,'input','fields_unique.json');fields=jsondecode(fileread(source));
if strcmp(mode,'smoke'),fields=fields(1:min(4,numel(fields)));end
stamp=struct('SourceSHA256',h1_sha256(source),'CodeSHA256',h1_sha256([mfilename('fullpath') '.m']), ...
 'Mode',mode,'ThetaDegrees',theta,'Stations',stations,'Rotations',rotations,'Amplitudes',amplitudes,'Perturbations',perturbations);
checkpoint=fullfile(outdir,'cohort_checkpoint.mat');cohort=cell(numel(fields),1);last=0;
if isfile(checkpoint)
 q=load(checkpoint,'stamp','cohort','last');
 if isequal(q.stamp,stamp),cohort=q.cohort;last=q.last;end
end
for i=last+1:numel(fields)
 z=baseline_canonical_field(fields(i));r=grid_metrics(z,theta,stations);r.ID=string(fields(i).ID);r.CaseName=string(fields(i).CaseName);r.ElementIndex=fields(i).ElementIndex;r.LoadCaseIndex=fields(i).LoadCaseIndex;
 cohort{i}=r;
 if mod(i,100)==0||i==numel(fields),last=i;save(checkpoint,'stamp','cohort','last','-v7.3');fprintf('Mechanism cohort %d/%d\n',i,numel(fields));end
end
writetable(struct2table(vertcat(cohort{:})),fullfile(outdir,'cohort_grid_metrics.csv'));
T=readtable(fullfile(stageRoot,'vendor','interaction','gain_trace','gain_control_members.csv'),'TextType','string');
keys=compose('%d_%s_%d_%d',T.CaseIndex,T.Arm,T.ElementID,T.LoadCase);[~,idx]=unique(keys,'stable');T=T(idx,:);
if strcmp(mode,'smoke'),T=T((T.CaseIndex==54|T.CaseIndex==60)&T.Arm=="a11"&T.ControlRole=="J_control",:);end
baseRows=cell(height(T),1);certRows=cell(height(T),1);maps=cell(height(T),1);interventionRows={};sensitivityRows={};
for gi=1:height(T)
 role=replace(T.ControlRole(gi),'_','');file=string(compose('c%03d_%s_e%04d_l%02d.json',T.CaseIndex(gi),T.Arm(gi),T.ElementID(gi),T.LoadCase(gi)));
 p=fullfile(stageRoot,'input','gain_control_fields',file);
 if ~isfile(p),file=string(compose('case%d_%s_%s.json',T.CaseIndex(gi),T.Arm(gi),role));p=fullfile(stageRoot,'vendor','interaction','gain_trace','control_fields',file);end
 assert(isfile(p),'baseline:missingControlField','Reconstruct this field before the full analysis: %s',p);
 f=jsondecode(fileread(p));z=baseline_canonical_field(f);
 name=string(compose('case%d_%s_E%d_L%d',T.CaseIndex(gi),T.Arm(gi),T.ElementID(gi),T.LoadCase(gi)));
 [r,g]=grid_metrics(z,theta,stations);r.ID=name;r.CaseIndex=T.CaseIndex(gi);r.Arm=T.Arm(gi);r.ElementID=T.ElementID(gi);r.LoadCase=T.LoadCase(gi);r.ControlRole=T.ControlRole(gi);r.SourceFile=string(file);r.SourceSHA256=string(h1_sha256(p));
 r.ArchivedJLower=T.JLower(gi);r.ArchivedJUpper=T.JUpper(gi);r.ArchivedRLower=T.RLower(gi);r.ArchivedRUpper=T.RUpper(gi);
 baseRows{gi}=r;maps{gi}=struct('ID',name,'Field',z,'Grid',g);
 opt=struct('Method','poly','Target','both','MaxBoxes',2048,'MaxDepth',32);c=baseline_decide(z,1,opt);
 cr=struct('ID',name,'JDecision',c.J.Decision,'RDecision',c.R.Decision,'JBoxes',c.J.BoxesEvaluated,'RBoxes',c.R.BoxesEvaluated, ...
  'JStopReason',string(c.J.StopReason),'RStopReason',string(c.R.StopReason),'Seconds',c.Seconds,'ArchivedJLower',T.JLower(gi),'ArchivedJUpper',T.JUpper(gi),'ArchivedRLower',T.RLower(gi),'ArchivedRUpper',T.RUpper(gi), ...
  'JConflictWithArchive',double(c.J.Decision==1&&T.JLower(gi)>1||c.J.Decision==-1&&T.JUpper(gi)<=1),'RConflictWithArchive',double(c.R.Decision==1&&T.RLower(gi)>1||c.R.Decision==-1&&T.RUpper(gi)<=1));
 certRows{gi}=cr;
 for angle=rotations
  rot=[cosd(angle),-sind(angle);sind(angle),cosd(angle)];
  for amplitude=amplitudes
   zi=z;zi.C=amplitude*(rot*z.C);rr=grid_metrics(zi,theta,stations);rr.ID=name;rr.CaseIndex=T.CaseIndex(gi);rr.Arm=T.Arm(gi);rr.Rotation_deg=angle;rr.Amplitude=amplitude;
   rr.RInvariantAbsError=abs(rr.RGrid-r.RGrid);interventionRows{end+1}=rr;
  end
 end
 for as=perturbations
  for rs=perturbations
   zi=z;zi.P=as*z.P;zi.M0=as*z.M0;zi.M1=as*z.M1;zi.C=as*z.C;zi.Ar=rs*z.Ar;zi.Br=rs*z.Br;zi.NE=rs*z.NE;
   rr=grid_metrics(zi,theta,stations);rr.ID=name;rr.CaseIndex=T.CaseIndex(gi);rr.Arm=T.Arm(gi);rr.ActionScale=as;rr.ResistanceScale=rs;sensitivityRows{end+1}=rr;
  end
 end
 fprintf('Gain mechanism %d/%d: %s\n',gi,height(T),name);
end
baseTable=struct2table(vertcat(baseRows{:}));certTable=struct2table(vertcat(certRows{:}));interventionTable=struct2table(vertcat(interventionRows{:}));sensitivityTable=struct2table(vertcat(sensitivityRows{:}));
writetable(baseTable,fullfile(outdir,'gain_base_grid_metrics.csv'));writetable(certTable,fullfile(outdir,'gain_continuous_decisions.csv'));
writetable(interventionTable,fullfile(outdir,'gain_rotation_amplitude_grid.csv'));writetable(sensitivityTable,fullfile(outdir,'gain_deterministic_sensitivity_grid.csv'));
analytic=analytic_family();writetable(analytic,fullfile(outdir,'analytic_relative_direction.csv'));
lambda=(0:0.025:4).';plateau=table(lambda,max(1,abs(1-lambda)),ones(size(lambda)),repmat(2,size(lambda)),'VariableNames',{'Lambda','JExact','RExact','ExitExact'});writetable(plateau,fullfile(outdir,'analytic_equality_plateau.csv'));
save(fullfile(outdir,'mechanism_native.mat'),'stamp','cohort','baseTable','certTable','interventionTable','sensitivityTable','maps','analytic','plateau','-v7.3');
ct=struct2table(vertcat(cohort{:}));gainContrasts=groupsummary(interventionTable,'ID',{'min','max'},'JGrid');
summary=struct('Mode',mode,'CohortFields',height(ct),'GainFields',height(T),'GridOrientationNodes',numel(theta),'DistinctOrientationNodes',numel(theta)-1,'GridStationNodes',numel(stations), ...
 'InterventionRows',height(interventionTable),'SensitivityRows',height(sensitivityTable),'GridJControls',sum(ct.GridControl=="J"),'GridRControls',sum(ct.GridControl=="R"),'GridNearEqual',sum(ct.GridControl=="near_equal"), ...
 'GainContinuousJPass',sum(certTable.JDecision==1),'GainContinuousJFail',sum(certTable.JDecision==-1),'GainContinuousJUnknown',sum(certTable.JDecision==0), ...
 'GainContinuousRPass',sum(certTable.RDecision==1),'GainContinuousRFail',sum(certTable.RDecision==-1),'GainContinuousRUnknown',sum(certTable.RDecision==0), ...
 'ArchiveDecisionConflicts',sum(certTable.JConflictWithArchive)+sum(certTable.RConflictWithArchive),'MaximumRInterventionChange',max(interventionTable.RInvariantAbsError), ...
 'InterventionJMin',min(interventionTable.JGrid),'InterventionJMax',max(interventionTable.JGrid),'LargestWithinFieldJRange',max(gainContrasts.max_JGrid-gainContrasts.min_JGrid), ...
 'SensitivityJMin',min(sensitivityTable.JGrid),'SensitivityJMax',max(sensitivityTable.JGrid),'MaximumBaselineViolationGrid',max(ct.J0Grid-ct.RGrid), ...
 'ElapsedSeconds',toc(started),'EvidenceLevel','Grid summaries and interventions are descriptive; only gain_continuous_decisions.csv contains continuous interval decisions at lambda=1.', ...
 'RayExitLevel','Minimum on the grid at its sampled endpoint envelope.', ...
 'InterventionSemantics','Rotate or scale the interior moment at fixed axial and endpoint fields after the solve.', ...
 'SensitivitySemantics','Actions P,M0,M1,C scaled together; Ar,Br,NE scaled together. Deterministic parameter envelope.');
writejson(fullfile(outdir,'summary.json'),summary);fprintf('Mechanism analysis complete: %d fields, %d interventions, %d sensitivity rows.\n',height(ct),height(interventionTable),height(sensitivityTable));
end
function [r,g]=grid_metrics(z,theta,s)
h=[ones(size(theta));cosd(theta);sind(theta)];pend=z.P*h;m0=z.M0*h;m1=z.M1*h;c=z.C*h;
raw=(1-s)*pend(1,:)+s*pend(2,:);p=max(raw,0);a1=(1-s)*m0(1,:)+s*m1(1,:);a2=(1-s)*m0(2,:)+s*m1(2,:);
v1=(4*s.*(1-s))*c(1,:);v2=(4*s.*(1-s))*c(2,:);alpha=z.AlphaNumerator/z.AlphaDenominator/z.NE;den=z.Br*(1-alpha*p);
assert(all(den>0,'all'),'baseline:mechanismDomain','Positive amplification denominator required.');
j=p/z.Ar+hypot(a1+v1,a2+v2)./den;j0=p/z.Ar+hypot(a1,a2)./den;
pm=max(max(pend,[],1),0);bm=max(hypot(m0(1,:),m0(2,:)),hypot(m1(1,:),m1(2,:)));rv=pm/z.Ar+bm./(z.Br*(1-alpha*pm));
[jm,ii]=max(j,[],'all');[si,ti]=ind2sub(size(j),ii);[rm,ri]=max(rv);j0m=max(j0,[],'all');
assert(j0m<=rm+1e-12*max(1,rm),'baseline:affineBaseline','Grid affine baseline exceeds endpoint envelope.');
alignment=(a1.*v1+a2.*v2)./(hypot(a1,a2).*hypot(v1,v2));
w=z.Br*(1-alpha*p).*(rm-p/z.Ar);an=hypot(a1,a2);aa=an.^2;vv=v1.^2+v2.^2;dotav=a1.*v1+a2.*v2;gap=(w-an).*(w+an);
tol=64*eps.*max(max(w.^2,aa),1);negative=gap<0&vv>0;bad=gap < -tol&vv>0;relativeGap=gap./max(max(w.^2,aa),1);minRelativeGap=min(relativeGap(vv>0),[],'all');if isempty(minRelativeGap),minRelativeGap=0;end;gap=max(gap,0);
ray=inf(size(vv));nz=vv>0;positive=nz&dotav>=0&gap>0;ray(positive)=gap(positive)./(dotav(positive)+sqrt(dotav(positive).^2+vv(positive).*gap(positive)));
negativeDot=nz&dotav<0;ray(negativeDot)=(-dotav(negativeDot)+sqrt(dotav(negativeDot).^2+vv(negativeDot).*gap(negativeDot)))./vv(negativeDot);ray(nz&dotav>=0&gap==0)=0;
if any(bad,'all'),ray(bad)=NaN;exit=NaN;xs=1;xt=1;rayStation=NaN;rayTheta=NaN;
else,[exit,xidx]=min(ray,[],'all');[xs,xt]=ind2sub(size(ray),xidx);rayStation=s(xs);rayTheta=theta(xt);end
delta=jm-rm;control="near_equal";if delta>1e-9,control="J";elseif delta< -1e-9,control="R";end
pmax=max(0,max(z.P(:,1)+hypot(z.P(:,2),z.P(:,3))));endnorm=max(bm);cnorm=max(hypot(c(1,:),c(2,:)));
r=struct('JGrid',jm,'RGrid',rm,'J0Grid',j0m,'JminusRGrid',delta,'GridControl',control,'JStation',s(si),'JTheta_deg',theta(ti),'RTheta_deg',theta(ri), ...
 'AlignmentCosineAtJ',alignment(ii),'RawCompressionAtJ',raw(ii),'CompressionAtJ',p(ii),'CurvatureNormAtJ',hypot(v1(ii),v2(ii)), ...
 'AffineMomentNormAtJ',hypot(a1(ii),a2(ii)),'PmaxOverNE',pmax/z.NE,'CurvatureOverEndpointMoment',cnorm/endnorm, ...
 'RayExitGridAtRGrid',exit,'RayExitWithoutClipping',exit,'RayContactStation',rayStation,'RayContactTheta_deg',rayTheta,'RayBaselineRoundoffClips',sum(negative&~bad,'all'),'RayInvalidBaselinePoints',sum(bad,'all'),'RayMinimumRelativeGap',minRelativeGap,'RawCrossesZero',min(raw,[],'all')<0&&max(raw,[],'all')>0);
if any(negative,'all'),r.RayExitWithoutClipping=NaN;end
if nargout>1,g=struct('Theta_deg',theta,'Station',s,'J',j,'J0',j0,'Rtheta',rv,'AlignmentCosine',alignment,'RayExit',ray);end
end
function tab=analytic_family()
phi=(0:1:180).';c=cosd(phi);exact=max(0,-3*c);tau=0.2+0.3/0.824;rows=[];
for k=1:numel(phi)
 for lambda=[0,0.5,1,1.5,2,2.5,3,3.5]
  midpoint=sqrt(0.3^2+2*0.3*0.2*lambda*c(k)+(0.2*lambda)^2);
  j=0.2+max(0.3,midpoint)/0.824;
  rows=[rows;phi(k),lambda,exact(k),tau,j,j-tau];
 end
end
tab=array2table(rows,'VariableNames',{'RelativeAngle_deg','Lambda','ExitExact','RExact','JExact','JminusRExact'});
end
function writejson(p,d)
fid=fopen(p,'w','n','UTF-8');assert(fid>=0);c=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(d),'char');
end
