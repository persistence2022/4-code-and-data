function report=ordered_pairs(project,out,indices)
if nargin<3,indices=[];end
base=fullfile(project,'vendor','computation');
orig=fullfile(base,'data','derived','response_tables','S4');
D=readtable(fullfile(orig,'design_identities.csv'),TextType='string');
S=readtable(fullfile(orig,'all_searches.csv'),TextType='string');
eligible=S.CaseIndex(S.Partition=="test" & S.Arm=="a10");
if isempty(indices),indices=eligible;end
assert(all(ismember(indices,eligible)) && numel(unique(indices))==numel(indices))
if ~isfolder(out),mkdir(out);end
prepared=jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
run=jsondecode(fileread(fullfile(base,'config','run_config.json')));
p=design_protocol();
summary=table();order=table();bounds=table();
for k=indices(:).'
 rows=D(D.CaseIndex==k,:);rec=prepared(strcmp({prepared.CaseName},rows.CaseName(1)));
 assert(isscalar(rec)&&strcmpi(clean_sha256(fullfile(base,rec.InputPath)),rec.SHA256))
 v=load(fullfile(base,rec.InputPath),'model','sections','cfg');s=v.sections;
 cfg=clean_normalize_material_table(v.cfg,s);
 cfg.Fatigue.MarkovWorkbook=fullfile(base,run.MarkovWorkbook);
 cfg.Frequency.TubularWorkbook=fullfile(base,run.TubularWorkbook);
 a=sections_for(rows(rows.Arm=="a10",:),s);
 b=sections_for(rows(rows.Arm=="a11",:),s);
 [ma,am]=lt_compute_mass(v.model,s,a,cfg.Material);
 [mb,bm]=lt_compute_mass(v.model,s,b,cfg.Material);
 A=S(S.CaseIndex==k & S.Arm=="a10",:);B=S(S.CaseIndex==k & S.Arm=="a11",:);
 assert(abs(ma-A.Mass_kg)<1e-7 && abs(mb-B.Mass_kg)<1e-7)
 change=find(a~=b);r=numel(change);assert(r<=32)
 last=2^r-1;first=0;
 for j=1:r
  if bm(change(j))<am(change(j)),first=bitset(first,j);end
 end
 queue=[sum(min(am,bm)),first,0];
 n=0;tested=0;put=1;peak=1;winner=nan;mass=nan;previous=-inf;
 while ~isempty(queue)
  queue=sortrows(queue,[1,2]);node=queue(1,:);queue(1,:)=[];
  m=node(2);n=n+1;
  ids=a;
  for j=1:r
   if bitget(m,j),ids(change(j))=b(change(j));end
  end
  cost=lt_compute_mass(v.model,s,ids,cfg.Material);
  assert(abs(cost-node(1))<1e-7 && cost>=previous);previous=cost;
  if m==0
   status=A.CommonNineStatus;origin="a10";
   if last==0,assert(B.CommonNineStatus==status);end
  elseif m==last
   status=B.CommonNineStatus;origin="a11";
  else
   q=design_evaluate(v.model,s,ids,cfg,p,true);tested=tested+1;origin="new";
   assert(q.FinalFreshEvaluation && q.ManufacturingTableThicknessCovered && height(q.ConstraintTable)==9);
   assert(abs(q.Mass_kg-cost)<1e-7);
   if q.Feasible,status="pass";
   elseif any(q.ConstraintTable.Status=="violation"),status="violation";
   else,status="unresolved";end
   c=q.ConstraintTable;c.CaseIndex=repmat(k,9,1);c.Mask=repmat(m,9,1);
   bounds=[bounds;c];
  end
  assert(status=="violation"||status=="pass",'ordered:gap','Refine this assignment before proceeding.')
  order=[order;table(k,n,m,cost,origin,status,VariableNames={'CaseIndex','Rank','Mask','Mass_kg','Source','Status'})];
  if status=="pass",winner=m;mass=cost;break;end
  for j=node(3)+1:r
   child=bitset(m,j,1-bitget(m,j));
   childIDs=ids;group=change(j);
   if bitget(child,j),childIDs(group)=b(group);else,childIDs(group)=a(group);end
   key=lt_compute_mass(v.model,s,childIDs,cfg.Material);
   assert(key>=cost);queue(end+1,:)=[key child j];put=put+1;
  end
  peak=max(peak,size(queue,1));
 end
 if isnan(winner),assert(n==2^r);end
 parents=1+(r>0);
 row=table(k,r,2^r,parents,2^r-parents,put,peak,n,tested,winner,mass,VariableNames={'CaseIndex','ChangedGroups','Combinations','KnownParents','AllNew','Generated','MaxQueue','Popped','NewChecks','WinningMask','WinningMass_kg'});
 summary=[summary;row];
 writetable(summary,fullfile(out,'mass_order.csv'));
 writetable(order,fullfile(out,'popped.csv'));
 if ~isempty(bounds),writetable(bounds,fullfile(out,'new_bounds.csv'));end
 fprintf('Case %d, new structural checks %d of %d, first feasible mask %g\n',k,tested,2^r-parents,winner)
end
report=struct('Geometries',height(summary),'Parents',sum(summary.KnownParents),'Exhaustive',sum(summary.AllNew),'NewChecks',sum(summary.NewChecks),'ConstraintRows',height(bounds),'Feasible',sum(isfinite(summary.WinningMask)),'Generated',sum(summary.Generated),'MaxQueue',max(summary.MaxQueue));
end
function ids=sections_for(row,sections)
assert(height(row)==1);
groups=split(row.OrderedGroupKey,';');ids=zeros(numel(groups),1);
for g=1:numel(groups)
 x=str2double(split(groups(g),':'));assert(x(1)==g);
 id=find(sections.D_mm==x(2)&sections.T_mm==x(3));assert(isscalar(id));ids(g)=id;
end
end
