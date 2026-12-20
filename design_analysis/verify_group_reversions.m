function verify_group_reversions(projectRoot, outputRoot, caseIndices)
if nargin<1
    projectRoot=fullfile(fileparts(fileparts(mfilename('fullpath'))),'project');
end
if nargin<2,outputRoot=fullfile(fileparts(mfilename('fullpath')),'results','counterfactual');end
if nargin<3,caseIndices=[6 24 25 26 30 34 36 44 54 60];end
if ~isfolder(outputRoot),mkdir(outputRoot);end
source=fullfile(projectRoot,'vendor','computation');
oldPath=path;restorePath=onCleanup(@()path(oldPath));
addpath(fullfile(source,'code','matlab'));
addpath(genpath(fullfile(source,'code','solver')));
addpath(fullfile(projectRoot,'vendor','interaction','code'),'-begin');
maxNumCompThreads(1);
prepared=jsondecode(fileread(fullfile(source,'config','prepared_models.json')));
run=jsondecode(fileread(fullfile(source,'config','run_config.json')));
D=readtable(fullfile(source,'data','derived','response_tables','S4','design_identities.csv'),TextType='string');
p=design_protocol();states=table();constraints=table();
startTime=datetime('now','TimeZone','Asia/Shanghai');
for ci=caseIndices
    rows=D(D.CaseIndex==ci,:);rec=prepared(strcmp({prepared.CaseName},rows.CaseName(1)));
    v=load(fullfile(source,rec.InputPath),'model','sections','cfg');model=v.model;sections=v.sections;
    cfg=clean_normalize_material_table(v.cfg,sections);
    cfg.Fatigue.MarkovWorkbook=fullfile(source,run.MarkovWorkbook);
    cfg.Frequency.TubularWorkbook=fullfile(source,run.TubularWorkbook);
    ids10=decode_ids(rows(rows.Arm=="a10",:),sections);
    ids11=decode_ids(rows(rows.Arm=="a11",:),sections);
    changed=find(ids10~=ids11);
    for restored=[-1;0;changed].'
        if restored==-1,ids=ids10;name="a10_baseline";
        elseif restored==0,ids=ids11;name="a11_baseline";
        else,ids=ids11;ids(restored)=ids10(restored);name="restore_group_"+restored;end
        timer=tic;q=design_evaluate(model,sections,ids,cfg,p,true);seconds=toc(timer);
        status="unresolved";
        if q.Feasible,status="pass";elseif any(q.ConstraintTable.Status=="violation"),status="violation";end
        row=table(ci,string(rec.CaseName),name,restored,status,q.Mass_kg,q.MaximumLower,q.MaximumRatio, ...
            sum(q.ConstraintTable.Status=="violation"),sum(q.ConstraintTable.Status=="unresolved"), ...
            q.Diagnostics.MaximumBasisReducedResidual,q.Diagnostics.ConditionEstimate,seconds, ...
            strjoin(string(ids.'),';'), ...
            VariableNames={'CaseIndex','CaseName','Intervention','RestoredGroup','CommonStatus','Mass_kg', ...
            'MaximumLower','MaximumUpper','ViolatedConstraints','UnresolvedConstraints', ...
            'BasisResidual','ConditionEstimate','EvaluatorSeconds','OrderedSectionIDs'});
        states=[states;row];
        c=q.ConstraintTable;c.CaseIndex=repmat(ci,height(c),1);c.Intervention=repmat(name,height(c),1);
        c.RestoredGroup=repmat(restored,height(c),1);constraints=[constraints;c];
        save(fullfile(outputRoot,sprintf('case_%02d_%s.mat',ci,name)),'q','ids','p','-v7');
        writetable(states,fullfile(outputRoot,'counterfactual_states.csv'));
        writetable(constraints,fullfile(outputRoot,'counterfactual_constraints.csv'));
        fprintf('DESIGN INTERVENTION case %d %s: %s, %.3f kg, %.3f s\n',ci,name,status,q.Mass_kg,seconds);
    end
end
report=struct('MATLAB',version,'Release',version('-release'),'StartAsiaShanghai',char(startTime), ...
    'EndAsiaShanghai',char(datetime('now','TimeZone','Asia/Shanghai')), ...
    'Cases',numel(caseIndices),'FreshBaselineSolves',sum(states.RestoredGroup<=0), ...
    'FreshGroupReversionSolves',sum(states.RestoredGroup>0),'FreshOptimizationSearches',0, ...
    'A10AllViolation',all(states.CommonStatus(states.RestoredGroup==-1)=="violation"), ...
    'A11AllPass',all(states.CommonStatus(states.RestoredGroup==0)=="pass"), ...
    'MaximumBasisResidual',max(states.BasisResidual), 'Protocol',p, ...
    'Scope','Final-design one-group reversions with fresh FE/fatigue/modal/common-nine evaluations.');
fid=fopen(fullfile(outputRoot,'counterfactual_execution.json'),'w','n','UTF-8');
fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);
assert(report.A10AllViolation && report.A11AllPass,'Baseline reconstruction changed status.');
end
function ids=decode_ids(row,sections)
chunks=split(row.OrderedGroupKey,';');ids=zeros(numel(chunks),1);
for g=1:numel(chunks)
    z=str2double(split(chunks(g),':'));assert(z(1)==g);
    index=find(sections.D_mm==z(2)&sections.T_mm==z(3));assert(isscalar(index));ids(g)=index;
end
end
