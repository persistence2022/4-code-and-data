function report=enumerate_sections(projectRoot,outputRoot,caseIndices)
if nargin<3,caseIndices=[];end
source=fullfile(projectRoot,'vendor','computation');
designs=fullfile(source,'data','derived','response_tables','S4');
D=readtable(fullfile(designs,'design_identities.csv'),TextType='string');
S=readtable(fullfile(designs,'all_searches.csv'),TextType='string');
indices=S.CaseIndex(S.Partition=="test"&S.Arm=="a10");
if isempty(caseIndices),caseIndices=indices;end
assert(all(ismember(caseIndices,indices))&&numel(unique(caseIndices))==numel(caseIndices));
assert(~isfolder(outputRoot)&&~isfile(outputRoot));mkdir(outputRoot);
prepared=jsondecode(fileread(fullfile(source,'config','prepared_models.json')));
run=jsondecode(fileread(fullfile(source,'config','run_config.json')));
p=design_protocol(); allstates=table(); allbounds=table(); fine=table(); modelInputs=table();
for ci=caseIndices(:).'
 rows=D(D.CaseIndex==ci,:);rec=prepared(strcmp({prepared.CaseName},rows.CaseName(1)));
 assert(isscalar(rec)&&strcmpi(clean_sha256(fullfile(source,rec.InputPath)),rec.SHA256));
 v=load(fullfile(source,rec.InputPath),'model','sections','cfg');
 model=v.model;sections=v.sections;
 cfg=clean_normalize_material_table(v.cfg,sections);
 cfg.Fatigue.MarkovWorkbook=fullfile(source,run.MarkovWorkbook);
 cfg.Frequency.TubularWorkbook=fullfile(source,run.TubularWorkbook);
 modelInputs=[modelInputs;table(ci,cfg.Design.TopDisplacementLimit,cfg.Design.LegSlendernessLimit,cfg.Design.BraceSlendernessLimit,cfg.Fatigue.GammaM,cfg.Fatigue.GammaN,cfg.Fatigue.GammaF,cfg.Fatigue.ReferenceThickness_mm,cfg.Fatigue.UltimateStrength_MPa,cfg.Fatigue.AllowableDamage,VariableNames={'CaseIndex','DriftLimit_mm','LegLimit','BraceLimit','GammaM','GammaN','GammaF','ReferenceThickness_mm','MeanStressParameter_MPa','AllowableDamage'})];
 a=sections_for(rows(rows.Arm=="a10",:),sections);
 b=sections_for(rows(rows.Arm=="a11",:),sections);
 change=find(a~=b); m=numel(change); assert(m<=20);
 order="";if m>0,order=string(strjoin(string(change.'),';'));end
 states=table(); bounds=table();
 for mask=0:2^m-1
  selected=[];if m>0,selected=change(logical(bitget(uint32(mask),1:m)));end
  ids=a;ids(selected)=b(selected);
  q=design_evaluate(model,sections,ids,cfg,p,true);
  hv=member_prepare_harmonics(direction_direction_harmonics(model,sections,ids,cfg,p.Direction),model.Elements.GroupID);
  finer=fatigue_fatigue_constraints(hv,model,cfg,0.1);
  assert(finer.Lower>=q.Fatigue.Lower-1e-10 && finer.Upper<=q.Fatigue.Upper+1e-10);
  [~,id]=max(finer.MemberLower);
  [~,iu]=max(finer.MemberUpper);
  group=model.Elements.GroupID(id);
  y=finer.MemberLowerY(id)/cfg.Fatigue.AllowableDamage;
  zz=finer.MemberZ(id)/cfg.Fatigue.AllowableDamage;
  fine=[fine;table(ci,mask,id,iu,group,model.Elements.GroupID(iu),model.Elements.MemberClass(id),finer.Lower,finer.Upper,y,zz,finer.CriticalAngles_deg(id),finer.TransferLower(id),finer.TransferMz(id), ...
    VariableNames={'CaseIndex','Mask','MemberLo','MemberHi','GroupLo','GroupHi','ClassLo','FatigueLo','FatigueHi','MyDamageLo','MzDamage','CriticalAngle_deg','MyTransferLo_MPa_per_Nmm','MzTransfer_MPa_per_Nmm'})];
  assert(q.FinalFreshEvaluation&&q.ManufacturingTableThicknessCovered&&height(q.ConstraintTable)==9);
  status="unresolved";
  if q.Feasible,status="pass";elseif any(q.ConstraintTable.Status=="violation"),status="violation";end
  gap=[max(q.DirectionCertificate.Summary.Gap),q.ElasticSection.Upper-q.ElasticSection.Lower,q.MemberEndStability.Upper-q.MemberEndStability.Lower];
  if q.Feasible
   assert(all(q.ConstraintTable.Status=="pass")&&all(gap<=1e-5+1e-12));
  end
  if mask==0,assert(status==S.CommonNineStatus(S.CaseIndex==ci&S.Arm=="a10"));end
  if mask==2^m-1,assert(status==S.CommonNineStatus(S.CaseIndex==ci&S.Arm=="a11"));end
  row=table(ci,mask,m,numel(selected),order,string(strjoin(string(ids.'),';')), ...
      q.Mass_kg,status,q.MaximumLower,q.MaximumRatio,gap(1),gap(2),gap(3),q.Diagnostics.MaximumBasisReducedResidual,q.Diagnostics.ConditionEstimate, ...
      VariableNames={'CaseIndex','Mask','GroupsChanged','GroupsAtA11','ChangedGroupOrder','SectionIDs','Mass_kg','Status','MaximumLower','MaximumUpper','DirectionGap','ElasticGap','EndpointGap','BasisResidual','ConditionEstimate'});
  states=[states;row];c=q.ConstraintTable;
  c.CaseIndex=repmat(ci,9,1);c.Mask=repmat(mask,9,1);
  bounds=[bounds;c];
  if mod(mask,8)==0||mask==2^m-1
   fprintf('Section combinations, case %d: %d/%d, feasible %d\n',ci,mask+1,2^m,sum(states.Status=="pass"));
  end
 end
 assert(height(unique(states(:,"SectionIDs")))==2^m);
 allstates=[allstates;states];allbounds=[allbounds;bounds];
 writetable(allstates,fullfile(outputRoot,'section_combinations.csv'));
 writetable(allbounds,fullfile(outputRoot,'section_bounds.csv'));
 writetable(fine,fullfile(outputRoot,'fatigue_resolution.csv'));
 writetable(modelInputs,fullfile(outputRoot,'structural_parameters.csv'));
end
report=struct('Cases',numel(caseIndices),'Designs',height(allstates),'Feasible',sum(allstates.Status=="pass"), ...
 'Violating',sum(allstates.Status=="violation"),'Unresolved',sum(allstates.Status=="unresolved"));
end
function ids=sections_for(row,sections)
assert(height(row)==1);
groups=split(row.OrderedGroupKey,';');ids=zeros(numel(groups),1);
for g=1:numel(groups)
 x=str2double(split(groups(g),':'));assert(x(1)==g);
 id=find(sections.D_mm==x(2)&sections.T_mm==x(3));assert(isscalar(id));ids(g)=id;
end
end
