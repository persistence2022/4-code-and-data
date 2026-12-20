function report=refine_sections(projectRoot,inputs,outputRoot)
base=fullfile(projectRoot,'vendor','computation');
prepared=jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
run=jsondecode(fileread(fullfile(base,'config','run_config.json')));
designs=readtable(fullfile(inputs,'section_combinations.csv'),TextType='string');
c=readtable(fullfile(inputs,'section_bounds.csv'),TextType='string');
t=readtable(fullfile(base,'data','derived','response_tables','S4','all_searches.csv'),TextType='string');
p=design_protocol();a=table();f=table();
if ~isfolder(outputRoot),mkdir(outputRoot);end
for ci=[3 34]
 name=t.CaseName(find(t.CaseIndex==ci,1));
 r=prepared(strcmp({prepared.CaseName},name));
 assert(isscalar(r)&&strcmpi(clean_sha256(fullfile(base,r.InputPath)),r.SHA256))
 v=load(fullfile(base,r.InputPath),'model','sections','cfg');
 cfg=clean_normalize_material_table(v.cfg,v.sections);
 cfg.Fatigue.MarkovWorkbook=fullfile(base,run.MarkovWorkbook);
 cfg.Frequency.TubularWorkbook=fullfile(base,run.TubularWorkbook);
 if ci==3
   masks=unique(c.Mask(c.CaseIndex==ci&c.Constraint=="Strength"&c.Status=="unresolved")).';
 else
   masks=[31 63 95 127];
 end
 for m=masks
   ids=str2double(split(designs.SectionIDs(designs.CaseIndex==ci&designs.Mask==m),';'));
   h=member_prepare_harmonics(direction_direction_harmonics(v.model,v.sections,ids,cfg,p.Direction),v.model.Elements.GroupID);
   h.Config.Optimization.GrowTolerance=p.FeasibilityTolerance;
   for e=1:h.NumberOfElements
    cache=h.System.ElementCache{e};sec=v.sections(cache.SectionID,:);
    L=cache.Length/sec.RadiusGyration_mm;
    phi(e)=column_phi_select(L,sec.Fy_MPa,cfg.Material.E,p.PrimaryRepairColumnCurve,p.GradeYield_MPa,p.PhiPolicy);
   end
   h.Phi=repmat(phi(1:h.NumberOfElements),1,h.NumberOfLoadCases);
   if ci==3
    opts=p.Direction;opts.AbsoluteTolerance=1e-5;opts.DecisionThreshold=NaN;
    cert=fullmember_certify_fullmember(h,opts,'continuous');s=cert.Summary(1,:);
    assert(s.Converged)
    assert(s.UpperBound<=1+p.FeasibilityTolerance||s.LowerBound>1+p.FeasibilityTolerance)
    a=[a;addvars(s,ci,m,Before=1,NewVariableNames={'CaseIndex','Mask'})];
    disp(a)
   else
    y=fatigue_fatigue_constraints(h,v.model,cfg,0.1);
    for j=1:h.NumberOfElements
      if y.MemberUpper(j)<max(y.MemberLower)-1e-8,continue;end
      f=[f;table(ci,m,j,v.model.Elements.GroupID(j),y.MemberLower(j),y.MemberUpper(j),y.MemberLowerY(j),y.MemberZ(j),y.CriticalAngles_deg(j), ...
       VariableNames={'CaseIndex','Mask','Member','Group','Lower','Upper','RotatingLower','Torsion','CriticalAngle_deg'})];
    end
   end
 end
end
assert(height(a)==2&&isequal(unique(f.Mask),[31;63;95;127]))
disp(f)
writetable(a,fullfile(outputRoot,'strength_refinement.csv'))
writetable(f,fullfile(outputRoot,'fatigue_controllers.csv'))
report=struct('StrengthRefinements',height(a),'CoGoverningCandidates',height(f),'Assignments',4);
end
