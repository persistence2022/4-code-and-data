function summary=baseline_mechanism_convergence(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
addpath(fullfile(stageRoot,'code','kernel'));
base=fullfile(stageRoot,'results','mechanisms');B=readtable(fullfile(base,'gain_base_grid_metrics.csv'),'TextType','string');
sizes=[91,33;181,65;361,129;721,257];rows={};started=tic;
for i=1:height(B)
 file=fullfile(stageRoot,'input','gain_control_fields',B.SourceFile(i));f=jsondecode(fileread(file));z=baseline_canonical_field(f);
 for level=1:size(sizes,1)
  row=independent_grid(z,sizes(level,1),sizes(level,2));row.ID=B.ID(i);row.Level=level;row.OrientationNodes=sizes(level,1);row.StationNodes=sizes(level,2);
  row.JUpperArchive=B.ArchivedJUpper(i);row.RUpperArchive=B.ArchivedRUpper(i);row.JExceedsArchivedUpper=row.JGrid>B.ArchivedJUpper(i)+1e-10;row.RExceedsArchivedUpper=row.RGrid>B.ArchivedRUpper(i)+1e-10;
  row.JBaselineImplementationAbsDiff=NaN;row.RBaselineImplementationAbsDiff=NaN;
  if level==2,row.JBaselineImplementationAbsDiff=abs(row.JGrid-B.JGrid(i));row.RBaselineImplementationAbsDiff=abs(row.RGrid-B.RGrid(i));end
  rows{end+1}=row;
 end
end
T=struct2table(vertcat(rows{:}));n=height(T);T.JAbsDiffFromFinest=zeros(n,1);T.RAbsDiffFromFinest=zeros(n,1);T.RayAbsDiffFromFinest=zeros(n,1);T.RayRelDiffFromFinest=zeros(n,1);T.JStationDiffFromFinest=zeros(n,1);T.JThetaWrappedDiffFromFinest=zeros(n,1);
monotonicFailures=0;
for i=1:height(B)
 ix=find(T.ID==B.ID(i));fine=T(ix(end),:);
 T.JAbsDiffFromFinest(ix)=abs(T.JGrid(ix)-fine.JGrid);T.RAbsDiffFromFinest(ix)=abs(T.RGrid(ix)-fine.RGrid);T.RayAbsDiffFromFinest(ix)=abs(T.RayExit(ix)-fine.RayExit);T.RayRelDiffFromFinest(ix)=abs(T.RayExit(ix)-fine.RayExit)/max(abs(fine.RayExit),eps);
 T.JStationDiffFromFinest(ix)=abs(T.JStation(ix)-fine.JStation);dt=abs(T.JTheta_deg(ix)-fine.JTheta_deg);T.JThetaWrappedDiffFromFinest(ix)=min(dt,360-dt);
 monotonicFailures=monotonicFailures+sum(diff(T.JGrid(ix))< -1e-12)+sum(diff(T.RGrid(ix))< -1e-12);
end
writetable(T,fullfile(base,'grid_convergence_29fields.csv'));levels=table;
for k=1:4
 q=T(T.Level==k,:);levels=[levels;table(k,sizes(k,1),sizes(k,2),max(q.JAbsDiffFromFinest),median(q.JAbsDiffFromFinest),max(q.RAbsDiffFromFinest),median(q.RAbsDiffFromFinest),max(q.RayRelDiffFromFinest),median(q.RayRelDiffFromFinest),max(q.JStationDiffFromFinest),max(q.JThetaWrappedDiffFromFinest),VariableNames={'Level','OrientationNodes','StationNodes','MaxJAbsDiff','MedianJAbsDiff','MaxRAbsDiff','MedianRAbsDiff','MaxRayRelativeDiff','MedianRayRelativeDiff','MaxStationDiff','MaxThetaDiff_deg'})];
end
writetable(levels,fullfile(base,'grid_convergence_summary.csv'));q=T(T.Level==2,:);
summary=struct('Fields',height(B),'Levels',4,'Rows',height(T),'Source','All29 control fields; independent numerical implementation', ...
 'FinestGrid',[721,257],'MaxIndependentJBaselineDiff',max(q.JBaselineImplementationAbsDiff),'MaxIndependentRBaselineDiff',max(q.RBaselineImplementationAbsDiff), ...
 'NonmonotoneNestedEnvelopeSteps',monotonicFailures,'JExceedsArchivedUpperCount',sum(T.JExceedsArchivedUpper),'RExceedsArchivedUpperCount',sum(T.RExceedsArchivedUpper), ...
 'InvalidRayRows',sum(~isfinite(T.RayExit)),'LargestBaselineJDifferenceToFinest',max(q.JAbsDiffFromFinest),'LargestBaselineRDifferenceToFinest',max(q.RAbsDiffFromFinest), ...
 'LargestBaselineRayRelativeDifferenceToFinest',max(q.RayRelDiffFromFinest),'ElapsedSeconds',toc(started), ...
 'Interpretation','Finest grid is a numerical refinement comparator; archived outward enclosures and actual interval decisions provide separate continuous evidence. Ray estimates use level-specific Rgrid, so ray-grid convergence need not be monotone.');
fid=fopen(fullfile(base,'grid_convergence_summary.json'),'w','n','UTF-8');cl=onCleanup(@()fclose(fid));fwrite(fid,jsonencode(summary),'char');
save(fullfile(base,'grid_convergence_native.mat'),'T','levels','summary');
assert(summary.MaxIndependentJBaselineDiff<=1e-12&&summary.MaxIndependentRBaselineDiff<=1e-12,'baseline:independentGrid','Independent baseline does not match.');
assert(monotonicFailures==0&&~any(T.JExceedsArchivedUpper|T.RExceedsArchivedUpper),'baseline:gridRefinement','Grid refinement conflicts with source envelopes.');
fprintf('Independent convergence: %d fields x4 grids; %.3g seconds.\n',height(B),summary.ElapsedSeconds);
end
function r=independent_grid(z,na,ns)
theta=linspace(0,360,na);x=linspace(0,1,ns).';H=[ones(1,na);cosd(theta);sind(theta)];pends=z.P*H;
Pi=max((1-x).*pends(1,:)+x.*pends(2,:),0);Q=z.M0*H;W=z.M1*H;K=z.C*H;
Ay=Q(1,:)+x.*(W(1,:)-Q(1,:));Az=Q(2,:)+x.*(W(2,:)-Q(2,:));Vy=4*x.*(1-x).*K(1,:);Vz=4*x.*(1-x).*K(2,:);
factor=z.Br*(1-(z.AlphaNumerator/z.AlphaDenominator)*Pi/z.NE);F=Pi/z.Ar+sqrt((Ay+Vy).^2+(Az+Vz).^2)./factor;
Pend=max(max(pends,[],1),0);Bend=max(sqrt(sum(Q.^2,1)),sqrt(sum(W.^2,1)));rv=Pend/z.Ar+Bend./(z.Br*(1-(z.AlphaNumerator/z.AlphaDenominator)*Pend/z.NE));R=max(rv);
[J,k]=max(F,[],'all');[si,ti]=ind2sub(size(F),k);
A=sqrt(Ay.^2+Az.^2);w=factor.*(R-Pi/z.Ar);V=Vy.^2+Vz.^2;b=Ay.*Vy+Az.*Vz;c=(w-A).*(w+A);nz=V>0;tol=64*eps.*max(max(w.^2,A.^2),1);bad=nz&c < -tol;c=max(c,0);
local=inf(size(c));aa=nz&b>=0&c>0;bb=nz&b<0;local(aa)=c(aa)./(sqrt(b(aa).^2+V(aa).*c(aa))+b(aa));local(bb)=(sqrt(b(bb).^2+V(bb).*c(bb))-b(bb))./V(bb);local(nz&b>=0&c==0)=0;
exit=min(local,[],'all');if any(bad,'all'),exit=NaN;end
r=struct('JGrid',J,'RGrid',R,'JStation',x(si),'JTheta_deg',theta(ti),'RayExit',exit,'InvalidRayPoints',sum(bad,'all'));
end
