function result = cb_optimize(model,sections,seed,cfg,p,checkpointFolder)
if nargin<6,checkpointFolder='';end
[ids,projection]=design_project_seed(sections,seed,p);allowed=design_allowed_sections(sections,p);history=table();count=0;best=[];bestIDs=[];failures={};
assert(strcmpi(p.AcceptanceDirectionMode,'continuous'),'design:DirectionMode','Continuous candidate acceptance is required.');
current=evaluate(ids,'seed',false);initial=current;
for iteration=1:p.MaximumGrowIterations
    if count>=p.MaximumEvaluations,break;end
    if current.OptimizationAcceptable
        verified=current;
        if verified.OptimizationAcceptable,best=verified;bestIDs=ids;current=verified;break;end
        current=verified;
    end
    if count>=p.MaximumEvaluations,break;end
    proposed=ids;violation=current.GroupRatio>1-p.OptimizationMargin+p.FeasibilityTolerance;
    if ~any(violation),violation(:)=true;end
    for g=find(violation).'
        mode=lower(char(current.GroupGoverning(g)));
        u=min(current.GroupRatio(g),p.MaximumRepairRatio);
        if strcmp(mode,'elasticcombinedbeamguard'),mode='strength';end
        if strcmp(mode,'memberendstabilityenvelope'),mode='stability';end
        if ismember(mode,{'strength','stability','slenderness'}),u=u*cfg.Design.UtilizationTarget;end
        if strcmp(mode,'s1fatigue'),mode='fatigue';end
        if strcmp(mode,'ratedfrequency'),mode='frequency-robust';u=p.FrequencyRepairRatio;end
        if strcmp(mode,'transitiondrift'),mode='top-displacement-linear-screen';end
        if strcmp(mode,'dovert'),mode='D-over-t-code';end
        proposed(g)=design_select_upgrade(ids(g),u,mode,sections,cfg,allowed);
    end
    if isequal(proposed,ids),break;end
    ids=proposed;current=evaluate(ids,'repair',false);
end
if isempty(best)&&current.OptimizationAcceptable&&count<p.MaximumEvaluations
    if current.OptimizationAcceptable,best=current;bestIDs=ids;end
end
if ~isempty(best)
    ids=bestIDs;
    for sweep=1:p.MaximumPolishSweeps
        improved=false;
        for g=1:numel(ids)
            candidates=find(allowed & sections.Area_mm2<sections.Area_mm2(ids(g))*(1-1e-12));
            candidates=flipud(candidates);
            distances=unique([1 2 3 4 8 16 32 64 128 256 512 numel(candidates)]);
            distances=distances(distances>=1&distances<=numel(candidates));
            candidates=candidates(distances);
            candidates=candidates(1:min(numel(candidates),p.PolishCandidatesPerGroup));
            candidates=flipud(candidates);
            for id=candidates.'
                if count>=p.MaximumEvaluations,break;end
                trial=ids;trial(g)=id;trialEval=evaluate(trial,'polish-trial',false);
                if ~trialEval.OptimizationAcceptable,continue;end
                if trialEval.OptimizationAcceptable&&trialEval.Mass_kg<best.Mass_kg
                    ids=trial;best=trialEval;bestIDs=ids;improved=true;break;
                end
            end
            if count>=p.MaximumEvaluations,break;end
        end
        if ~improved||count>=p.MaximumEvaluations,break;end
    end
    ids=bestIDs;
end
final=evaluate(ids,'final-fresh',true);
result.SeedSectionID=seed(:);result.Projection=projection;result.ProjectedSeedSectionID=projection.ProjectedSectionID;
result.Initial=initial;result.Final=final;result.SectionID=ids;
result.History=history;result.Failures=failures;result.Evaluations=count;
result.Feasible=final.Feasible;result.BudgetReached=count-1>=p.MaximumEvaluations;
result.GlobalOptimalityCertified=false;result.FullSingleGroupLocalOptimalityCertified=false;
result.AcceptanceDirectionMode=p.AcceptanceDirectionMode;
result.Scope=p.Scope;result.Protocol=p;
    function e=evaluate(x,phase,isFinal)
        count=count+1;timer=tic;
        try
            e=cb_evaluate(model,sections,x,cfg,p,isFinal);
            row=table(count,string(phase),e.Mass_kg,e.MaximumRatio,e.GridFeasible, ...
                e.Feasible,isFinal,toc(timer),string(''),e.MaximumLower,e.DecisionResolved,e.OptimizationAcceptable,string(e.EvaluationStage), ...
                'VariableNames',{'Evaluation','Phase','Mass_kg','MaximumRatio', ...
                'GridFeasible','FinalFeasible','ContinuousCheck','Seconds','Error','MaximumLower','DecisionResolved','OracleAccepted','EvaluationStage'});
        catch ME
            failures{end+1}=getReport(ME,'extended','hyperlinks','off');
            row=table(count,string(phase),lt_compute_mass(model,sections,x,cfg.Material), ...
                inf,false,false,isFinal,toc(timer),string(ME.identifier),inf,false,false,string('solver-exception'), ...
                'VariableNames',{'Evaluation','Phase','Mass_kg','MaximumRatio', ...
                'GridFeasible','FinalFeasible','ContinuousCheck','Seconds','Error','MaximumLower','DecisionResolved','OracleAccepted','EvaluationStage'});
            row.SectionIDs=strjoin(string(x(:).'),',');
            history=[history;row];
            checkpoint(x,phase);
            rethrow(ME);
        end
        row.SectionIDs=strjoin(string(x(:).'),',');
        history=[history;row];
        checkpoint(x,phase);
        fprintf('Design %s eval=%d %s mass=%.3f max=%.6g final=%d\n',cfg.CaseName,count,phase,e.Mass_kg,e.MaximumRatio,e.Feasible);
    end
    function checkpoint(x,phase)
        if isempty(checkpointFolder),return;end
        state=struct('Evaluation',count,'Phase',phase,'TrialSectionIDs',x,'BestSectionIDs',bestIDs, ...
            'History',history,'FailureMessages',{failures},'RestartPolicy','Retain attempt; restart this case from its fixed seed.');
        csvTemp=fullfile(checkpointFolder,'history_partial.csv.tmp');
        writetable(history,csvTemp,FileType='text',Delimiter=',',Encoding='UTF-8');
        movefile(csvTemp,fullfile(checkpointFolder,'history_partial.csv'),'f');
        matTemp=fullfile(checkpointFolder,'evaluation_state.mat.tmp');save(matTemp,'state','-v7');
        movefile(matTemp,fullfile(checkpointFolder,'evaluation_state.mat'),'f');
    end
end
