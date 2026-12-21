function weighted_trials(dataRoot,out,indices,arms,rule)
% Independent catalogue searches, one worker per disjoint case set.
orig=path; done=onCleanup(@()path(orig));
maxNumCompThreads(1);
base=fullfile(dataRoot,'project','vendor','computation');
solver=fullfile(base,'code','solver','structural_design');
addpath(genpath(fullfile(dataRoot,'project','code')));
addpath(genpath(fullfile(base,'code')));
addpath(fullfile(dataRoot,'project','vendor','interaction','code'),'-begin');
addpath(genpath(fullfile(base,'code','solver')));
ep=fullfile(solver,'02_code','member_envelope');
addpath(ep,fullfile(solver,'02_code','section_design'),fullfile(solver,'control_boundary','code'));
if strcmp(rule,'gradient')
    ep=fullfile(fileparts(mfilename('fullpath')),'private_rule');
    addpath(ep,'-begin');
else
    assert(strcmp(rule,'unit'))
end
assert(strcmp(which('endpoint_point'),fullfile(ep,'endpoint_point.m')))
assert(strcmp(which('endpoint_bound'),fullfile(ep,'endpoint_bound.m')))
cfg0=jsondecode(fileread(fullfile(base,'config','run_config.json')));
T=readtable(fullfile(base,'data','derived','cohort.csv'),TextType='string');
prepared=jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
if isempty(indices),indices=T.CaseIndex(T.Partition=="test");end
assert(all(ismember(indices,T.CaseIndex(T.Partition=="test"))))
assert(all(ismember(string(arms),["a01","a11","a10","a00"])))
for c=indices(:).'
    row=T(T.CaseIndex==c,:);rec=prepared(strcmp({prepared.CaseName},row.CaseName));
    file=fullfile(base,rec.InputPath);assert(strcmpi(clean_sha256(file),rec.SHA256));
    s=load(file,'model','sections','seed','cfg');
    cfg=clean_normalize_material_table(s.cfg,s.sections);
    cfg.Fatigue.MarkovWorkbook=fullfile(base,cfg0.MarkovWorkbook);
    cfg.Frequency.TubularWorkbook=fullfile(base,cfg0.TubularWorkbook);
    for arm=string(arms(:)).'
        folder=fullfile(out,rule,char(arm),sprintf('c%02d',c));
        assert(~isfolder(folder),'Provide a new directory for each case and rule.')
        mkdir(folder);
        p=cb_protocol(char(arm));
        if strcmp(rule,'gradient')
            p.MemberEndStability='Signed local end-moment ratios in both bending planes, with a unit multiplier for a zero pair.';
        end
        p.CacheFolder=fullfile(folder,'cache');
        p.TraceFolder=fullfile(folder,'traces');
        result=cb_optimize(s.model,s.sections,s.seed,cfg,p,'');
        common=design_evaluate(s.model,s.sections,result.SectionID,cfg,design_protocol(),true);
        assert(isempty(result.Failures)&&height(result.History)<=49)
        assert(isequal(result.ProjectedSeedSectionID(:),str2double(split(result.History.SectionIDs(1),','))))
        writetable(result.History,fullfile(folder,'history.csv'));
        writetable(common.ConstraintTable,fullfile(folder,'common.csv'));
        writetable(result.Final.ConstraintTable,fullfile(folder,'active.csv'));
        status=table(c,arm,string(rule),common.Mass_kg,result.Feasible,common.Feasible,...
           strjoin(string(result.SectionID(:)),';'),strjoin(string(result.ProjectedSeedSectionID(:)),';'),...
           height(result.History),common.MemberEndStability.BoxEvaluations,...
           'VariableNames',{'CaseIndex','Arm','Rule','Mass_kg','ActivePass','NinePass','SectionIDs','SeedIDs','Calls','EndBoxes'});
        writetable(status,fullfile(folder,'return.csv'));
    end
end
end
