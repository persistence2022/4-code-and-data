function [h,model,sections,ids,cfg]=interaction_state(root,caseIndex,arm)
prepared=jsondecode(fileread(fullfile(root,'config','prepared_models.json')));
A=readtable(fullfile(root,'data','derived','response_tables','S4','all_searches.csv'),TextType='string');ar=A(A.CaseIndex==caseIndex&A.Arm==string(arm),:);assert(height(ar)==1);rec=prepared(strcmp({prepared.CaseName},ar.CaseName));
run=jsondecode(fileread(fullfile(root,'config','run_config.json')));s=load(fullfile(root,rec.InputPath),'model','sections','cfg');model=s.model;sections=s.sections;
cfg=clean_normalize_material_table(s.cfg,sections);cfg.Fatigue.MarkovWorkbook=fullfile(root,run.MarkovWorkbook);cfg.Frequency.TubularWorkbook=fullfile(root,run.TubularWorkbook);
T=readtable(fullfile(root,'data','derived','response_tables','S4','design_identities.csv'),TextType='string');row=T(T.CaseName==string(rec.CaseName)&T.Arm==string(arm),:);assert(height(row)==1);
chunks=split(row.OrderedGroupKey,';');ids=zeros(height(model.Groups),1);
for g=1:numel(chunks),v=str2double(split(chunks(g),':'));assert(numel(v)==3&&v(1)==g);idx=find(abs(sections.D_mm-v(2))<1e-9&abs(sections.T_mm-v(3))<1e-9);assert(isscalar(idx));ids(g)=idx;end
assert(numel(chunks)==numel(ids));p=design_protocol();opts=p.Direction;raw=direction_direction_harmonics(model,sections,ids,cfg,opts);h=member_prepare_harmonics(raw,model.Elements.GroupID);
phi=zeros(h.NumberOfElements,1);
for e=1:h.NumberOfElements,c=h.System.ElementCache{e};ss=sections(c.SectionID,:);lam=c.Length/ss.RadiusGyration_mm;if model.Elements.MemberClass(e)==1,lam=lam*cfg.Design.EffectiveLengthFactorLeg;else,lam=lam*cfg.Design.EffectiveLengthFactorBrace;end;phi(e)=column_phi_select(lam,ss.Fy_MPa,cfg.Material.E,p.PrimaryRepairColumnCurve,p.GradeYield_MPa,p.PhiPolicy);end
h.Phi=repmat(phi.',1,h.NumberOfLoadCases);h.Config.Optimization.GrowTolerance=p.FeasibilityTolerance;
end
