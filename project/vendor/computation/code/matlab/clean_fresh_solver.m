function report=clean_fresh_solver(root,mode,out,indices,arms,config,logdir)
priorPath=path;restorePath=onCleanup(@()path(priorPath));
solver=fullfile(root,'code','solver');stage=fullfile(solver,'structural_design','control_boundary');
addpath(genpath(solver));
addpath(fullfile(solver,'structural_design','02_code','member_envelope'),fullfile(solver,'structural_design','02_code','section_design'),fullfile(stage,'code'));
T=readtable(fullfile(root,'data','derived','cohort.csv'),TextType='string');
prepared=jsondecode(fileread(fullfile(root,'config','prepared_models.json')));
if isempty(indices)
 if strcmp(mode,'evaluate'),indices=config.DefaultSmokeCaseIndex;else,indices=T.CaseIndex(T.Partition==string(config.DefaultSolvePartition));end
end
assert(all(ismember(indices,T.CaseIndex))&&numel(unique(indices))==numel(indices));
if isempty(arms),arms=cellstr(string(config.DefaultSolveArms));end
arms=string(arms);assert(all(ismember(arms,["a00","a01","a10","a11"])));
rows=table();calls=0;fresh=0;cachehits=0;optimizations=0;materialRecords={};
for k=indices(:).'
 row=T(T.CaseIndex==k,:);rec=prepared(strcmp({prepared.CaseName},row.CaseName));assert(isscalar(rec));
 file=fullfile(root,rec.InputPath);assert(strcmpi(clean_sha256(file),rec.SHA256));
 s=load(file,'model','sections','seed','cfg');
 [cfg,materialInfo]=clean_normalize_material_table(s.cfg,s.sections);
 materialInfo.CaseName=char(row.CaseName);materialInfo.SourceInputPath=rec.InputPath;
 materialInfo.SourceInputSHA256=rec.SHA256;materialRecords{end+1}=materialInfo;
 clean_json(fullfile(logdir,'material_table_normalizations.json'),materialRecords);
 fprintf('Material table %s: %s; %d catalogue strengths unchanged.\n',char(row.CaseName),materialInfo.Status,materialInfo.CatalogueRowsChecked);
 cfg.Fatigue.MarkovWorkbook=fullfile(root,config.MarkovWorkbook);cfg.Frequency.TubularWorkbook=fullfile(root,config.TubularWorkbook);
 folder=fullfile(out,char(row.CaseName));mkdir(folder);
 if strcmp(mode,'evaluate')
  p=design_protocol();[ids,projection]=design_project_seed(s.sections,s.seed,p);
  result=design_evaluate(s.model,s.sections,ids,cfg,p,true);calls=calls+1;fresh=fresh+1;
  save(fullfile(folder,'fresh_seed_evaluation.mat'),'result','projection','ids','cfg','-v7');
  writetable(result.ConstraintTable,fullfile(folder,'fresh_constraints.csv'));
  rows=[rows;table(k,row.CaseName,"fresh_seed_common_nine",result.Mass_kg,result.Feasible,VariableNames={'CaseIndex','CaseName','Operation','Mass_kg','Feasible'})];
 else
  for arm=arms(:).'
   af=fullfile(folder,char(arm));mkdir(af);p=cb_protocol(char(arm));scratch=fullfile(logdir,char(row.CaseName),char(arm));p.CacheFolder=fullfile(scratch,'cache');p.TraceFolder=fullfile(scratch,'traces');
   result=cb_optimize(s.model,s.sections,s.seed,cfg,p,af);optimizations=optimizations+1;
   traces=dir(fullfile(p.TraceFolder,'trace_*.mat'));calls=calls+numel(traces);
   for ti=1:numel(traces)
    tr=load(fullfile(traces(ti).folder,traces(ti).name),'trace');cachehits=cachehits+double(tr.trace.CacheHit);fresh=fresh+double(~tr.trace.CacheHit);
   end
   common=design_evaluate(s.model,s.sections,result.SectionID,cfg,design_protocol(),true);calls=calls+1;fresh=fresh+1;
   save(fullfile(af,'fresh_search.mat'),'result','common','cfg','p','-v7');writetable(result.History,fullfile(af,'history.csv'));writetable(common.ConstraintTable,fullfile(af,'common_nine.csv'));
   rows=[rows;table(k,row.CaseName,arm,common.Mass_kg,common.Feasible,VariableNames={'CaseIndex','CaseName','Operation','Mass_kg','Feasible'})];
  end
 end
end
writetable(rows,fullfile(out,'fresh_summary.csv'));
report=struct('Status','PASS_FRESH_NUMERICAL_EXECUTION','Mode',mode,'Cases',numel(indices),'EvaluatorCalls',calls,'StructuralEvaluations',fresh,'WithinRunCacheHits',cachehits,'OptimizationRuns',optimizations,'RecordedResultsReused',false,'PreparedModelAndSeedInputsReused',true,'WorkbooksRelocatedOnly',false,'WorkbookPathsRelocated',true,'MaterialTableNormalizations',{materialRecords},'Rows',table2struct(rows));
loaded=inmem('-completenames');report.LoadedPackagedFunctions=loaded(startsWith(loaded,root));
end
