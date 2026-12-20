function report=reconstruct_fields(root,output)
base=fullfile(root,'vendor','computation');
prepared=jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
S=readtable(fullfile(base,'data','derived','response_tables','S4','all_searches.csv'),TextType='string');
F=jsondecode(fileread(fullfile(root,'input','fields_all1536.json')));
orig=readtable(fullfile(root,'input','gain_control_fields','role_to_field_map.csv'),TextType='string');
R=table();G=table();rel=table();p=design_protocol();
for k=unique(S.CaseIndex(S.Partition=="test")).'
 [h,model,sections,ids,cfg]=interaction_state(base,k,'a11');
 cas=S.CaseName(S.CaseIndex==k & S.Arm=="a11");
 rec=prepared(strcmp({prepared.CaseName},cas));src=fullfile(base,rec.InputPath);
 assert(isscalar(rec)&&strcmpi(clean_sha256(src),rec.SHA256));
 q=load(src,'seed');seed=q.seed(:);
 [ps,~]=design_project_seed(sections,seed,p);
 len=cellfun(@(v) v.Length,h.System.ElementCache);len=len(:);
 rr=sections.RadiusGyration_mm(seed(model.Elements.GroupID));
 rank=len./rr(:);
 for kind=1:2
  rows=F(strcmp({F.CaseName},cas)&[F.MemberClass]==kind);
  assert(numel(rows)==16);e=rows(1).ElementIndex;grp=model.Elements.GroupID(e);
  assert(model.Elements.MemberClass(e)==kind && all([rows.ElementIndex]==e));
  rel=[rel;table(k,e,string(char(double(model.Release(e,:))+48)),VariableNames={'CaseIndex','Element','ReleasePattern'})];
  x=rows(1).SeedSelection;
  assert(abs(rank(e)-x.SeedLoverR)<1e-9 && seed(grp)==x.SeedSectionID);
  err=zeros(numel(rows),1);
  for j=1:numel(rows)
   new=baseline_canonical_field(interaction_field(h,e,rows(j).LoadCaseIndex));
   err(j)=difference(new,rows(j));
  end
  vmax=max(rank(model.Elements.MemberClass==kind));
  R=[R;table(k,cas,kind,e,grp,seed(grp),ps(grp),ids(grp),rank(e),vmax,max(err),VariableNames={'CaseIndex','CaseName','Class','Element','Group','SeedID','ProjectedID','FinalID','SeedLoverR','MaximumSeedLoverR','ScaledError'})];
 end
 if any(orig.CaseIndex==k)
  for arm=["a10","a11"]
   if arm=="a11",ha=h;else,ha=interaction_state(base,k,arm);end
   rows=orig(orig.CaseIndex==k&orig.Arm==arm,:);
   for j=1:height(rows)
    q=rows(j,:);z=jsondecode(fileread(fullfile(root,'input',q.FieldFile)));
    new=baseline_canonical_field(interaction_field(ha,q.ElementID,q.LoadCase));
    G=[G;table(k,arm,q.ElementID,q.LoadCase,model.Elements.MemberClass(q.ElementID),difference(new,z.CanonicalField),VariableNames={'CaseIndex','Arm','Element','Load','Class','ScaledError'})];
   end
  end
 end

end
assert(height(R)==96&&height(G)==40&&max(abs(R.MaximumSeedLoverR-R.SeedLoverR))<1e-9);
assert(max(R.ScaledError)<1e-7&&max(G.ScaledError)<1e-7,'The recomputed action fields differ from the supplied values.');
assert(height(rel)==96);
writetable(rel,fullfile(output,'field_releases.csv'));
writetable(R,fullfile(output,'field_selection.csv'));writetable(G,fullfile(output,'control_selection.csv'));
report=struct('Fields',height(R)*16,'Cases',height(R)/2,'ControlRoles',height(G),'MaxError',max(R.ScaledError),'MaximumDeviationFromMax',max(abs(R.MaximumSeedLoverR-R.SeedLoverR)),'MaxRoleError',max(G.ScaledError));disp(report)
end
function e=difference(u,v)
e=0;
for item={'M0','M1','P','C','Ar','Br','NE','AlphaNumerator','AlphaDenominator'}
 a=u.(item{1});b=v.(item{1});
 e=max(e,max(abs(a(:)-b(:))./max(1,abs(b(:)))));
end
end
