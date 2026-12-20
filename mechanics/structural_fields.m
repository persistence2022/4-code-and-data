function report=structural_fields(project,inputs,output,cases)
base=fullfile(project,'vendor','computation');
A=readtable(fullfile(inputs,'section_combinations.csv'),TextType='string');
A=A(A.Status=="pass",:);
if nargin<4||isempty(cases),cases=unique(A.CaseIndex);end
A=A(ismember(A.CaseIndex,cases),:);
assert(height(A)>0&&numel(unique(cases))==numel(cases));
prepared=jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
cohort=readtable(fullfile(base,'data','derived','cohort.csv'),TextType='string');
run=jsondecode(fileread(fullfile(base,'config','run_config.json')));
p=design_protocol();N=0;members=table();
if ~isfolder(output),mkdir(output);end
for ci=unique(A.CaseIndex).'
 rec=prepared(strcmp({prepared.CaseName},cohort.CaseName(cohort.CaseIndex==ci)));
 assert(isscalar(rec)&&strcmpi(clean_sha256(fullfile(base,rec.InputPath)),rec.SHA256));
 v=load(fullfile(base,rec.InputPath),'model','sections','cfg');
 m=v.model;s=v.sections;cfg=clean_normalize_material_table(v.cfg,s);
 cfg.Fatigue.MarkovWorkbook=fullfile(base,run.MarkovWorkbook);
 cfg.Frequency.TubularWorkbook=fullfile(base,run.TubularWorkbook);
 assert(isequal(cfg.Load.Matrix([5,13],:),cfg.Load.Matrix([3,9],:)));
 assert(height(unique(cfg.Load.Matrix,'rows'))==14);
 assert(cfg.Design.EffectiveLengthFactorLeg==1&&cfg.Design.EffectiveLengthFactorBrace==1);
 n=height(m.Elements);
 members=[members;table(repmat(ci,n,1),(1:n).',m.Elements.GroupID,m.Elements.MemberClass,VariableNames={'CaseIndex','Member','Group','MemberClass'})];
 for i=find(A.CaseIndex==ci).'
  ids=str2double(split(A.SectionIDs(i),';'));assert(height(m.Groups)==numel(ids));
  assert(abs(A.Mass_kg(i)-lt_compute_mass(m,s,ids,cfg.Material))<1e-6)
  u=member_prepare_harmonics(direction_direction_harmonics(m,s,ids,cfg,p.Direction),m.Elements.GroupID);
  n=u.NumberOfElements;L=zeros(n,1);phi=L;
  for e=1:n
   cache=u.System.ElementCache{e};sec=s(cache.SectionID,:);
   L(e)=cache.Length/sec.RadiusGyration_mm;
   phi(e)=column_phi_select(L(e),sec.Fy_MPa,cfg.Material.E,p.PrimaryRepairColumnCurve,p.GradeYield_MPa,p.PhiPolicy);
  end
  u.Phi=repmat(phi.',1,u.NumberOfLoadCases);
  b=[u.ActionI0;u.ActionIc;u.ActionIs;u.ActionJ0;u.ActionJc;u.ActionJs;u.SpatialQuadratic(2:3,:)/4;u.Phi.*u.AxialScale;u.BendingScale;u.NEuler];
  assert(isequal(b(:,u.LoadCaseIndex==3),b(:,u.LoadCaseIndex==5))&&isequal(b(:,u.LoadCaseIndex==9),b(:,u.LoadCaseIndex==13)));
  col=~ismember(u.LoadCaseIndex,[5 13]);
  x=[u.ElementIndex;u.LoadCaseIndex;b];
  x=x(:,col);assert(isequal(size(x),[25 14*n])&&all(isfinite(x),'all'));
  fid=fopen(fullfile(output,sprintf('tower_%03d_%03d.bin',ci,A.Mask(i))),'w','ieee-le');assert(fid~=-1);
  count=fwrite(fid,x,'double');fclose(fid);assert(count==numel(x));
  N=N+width(x);
 end
 fprintf('All-member fields, case %d, cumulative count %d\n',ci,N)
end
writetable(members,fullfile(output,'tower_members.csv'));
report=struct('Geometries',numel(unique(A.CaseIndex)),'Designs',height(A),'Fields',N);
end
