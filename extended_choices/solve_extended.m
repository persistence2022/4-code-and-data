function [assignments, bounds] = solve_extended(outputDir, root)
if nargin < 2, root = fileparts(fileparts(mfilename('fullpath'))); end
if nargin < 1, outputDir = tempname; end
assert(~isfolder(outputDir) && ~isfile(outputDir), 'Choose a new output directory.');
mkdir(outputDir);
project = fullfile(root, 'project');
base = fullfile(project, 'vendor', 'computation');
priorPath = path;
priorThreads = maxNumCompThreads;
restore = onCleanup(@() restoreSettings(priorPath, priorThreads));
addpath(genpath(fullfile(project, 'code')));
addpath(genpath(fullfile(base, 'code')));
addpath(fullfile(project, 'vendor', 'interaction', 'code'), '-begin');
maxNumCompThreads(1);
p = design_protocol();
models = jsondecode(fileread(fullfile(base,'config','prepared_models.json')));
run = jsondecode(fileread(fullfile(base,'config','run_config.json')));
D = readtable(fullfile(base,'data','derived','response_tables','S4','design_identities.csv'),TextType='string');
R = readtable(fullfile(root,'reassessment','decisions.csv'),TextType='string');
P = readtable(fullfile(root,'results','combinations','section_combinations.csv'),TextType='string');
assignments = table();
bounds = table();
for ci = unique(P.CaseIndex).'
    flags = R(R.CaseIndex==ci & R.Arm=="a01",:);
    assert(height(flags)==1);
    if flags.Nine~=1, continue; end
    rows = D(D.CaseIndex==ci,:);
    rec = models(strcmp({models.CaseName},rows.CaseName(1)));
    assert(isscalar(rec) && strcmpi(clean_sha256(fullfile(base,rec.InputPath)),rec.SHA256));
    v = load(fullfile(base,rec.InputPath),'model','sections','cfg');
    a = sectionsFor(rows(rows.Arm=="a10",:),v.sections);
    b = sectionsFor(rows(rows.Arm=="a11",:),v.sections);
    c = sectionsFor(rows(rows.Arm=="a01",:),v.sections);
    if all(c==a | c==b), continue; end
    cfg = clean_normalize_material_table(v.cfg,v.sections);
    cfg.Fatigue.MarkovWorkbook = fullfile(base,run.MarkovWorkbook);
    cfg.Frequency.TubularWorkbook = fullfile(base,run.TubularWorkbook);
    choices = cell(numel(a),1);
    for g = 1:numel(a)
        choices{g} = unique([a(g), b(g), c(g)], 'stable');
    end
    n = cellfun(@numel,choices);
    for k = 0:prod(n)-1
        t = k;
        ids = zeros(size(a));
        for g=1:numel(a)
            ids(g) = choices{g}(mod(t,n(g))+1);
            t = floor(t/n(g));
        end
        q = design_evaluate(v.model,v.sections,ids,cfg,p,true);
        assert(q.FinalFreshEvaluation && q.ManufacturingTableThicknessCovered);
        B = q.ConstraintTable;
        assert(height(B)==9 && all(B.Lower <= B.Upper+1e-10));
        gaps = [max(q.DirectionCertificate.Summary.Gap), ...
                q.ElasticSection.Upper-q.ElasticSection.Lower, ...
                q.MemberEndStability.Upper-q.MemberEndStability.Lower];
        if q.Feasible
            assert(all(B.Status=="pass") && all(gaps <= 1e-5+1e-12));
            status = "pass";
        else
            assert(any(B.Status=="violation"),'Unresolved assignment.');
            status = "violation";
        end
        key = strjoin(string(ids.'),';');
        original = P(P.CaseIndex==ci & P.SectionIDs==key,:);
        paired = all(ids==a | ids==b);
        assert(height(original)==double(paired));
        if paired
            assert(status==original.Status && abs(q.Mass_kg-original.Mass_kg)<1e-5);
        end
        if isequal(ids,c), assert(q.Feasible); end
        T = table(ci,k,double(paired),double(isequal(ids,c)),key,q.Mass_kg,status, ...
            q.MaximumLower,q.MaximumRatio,gaps(1),gaps(2),gaps(3), ...
            'VariableNames',{'CaseIndex','Choice','InPair','IsA01','SectionIDs','Mass_kg','Status', ...
            'MaximumLower','MaximumUpper','DirectionGap','ElasticGap','EndpointGap'});
        assignments = [assignments;T];
        B.CaseIndex = repmat(ci,9,1);
        B.Choice = repmat(k,9,1);
        bounds = [bounds;B];
        fprintf('Case %d, choice %d of %d, %.6f kg, %s\n',ci,k+1,prod(n),q.Mass_kg,status);
    end
    writetable(assignments, fullfile(outputDir,'assignments.csv'));
    writetable(bounds, fullfile(outputDir,'bounds.csv'));
end
assert(height(assignments)==40 && sum(assignments.InPair)==6 && sum(assignments.IsA01)==3);
end

function ids = sectionsFor(row,sections)
assert(height(row)==1);
parts = split(row.OrderedGroupKey,';');
ids = zeros(numel(parts),1);
for g = 1:numel(parts)
    x = str2double(split(parts(g),':'));
    assert(x(1)==g);
    id = find(sections.D_mm==x(2) & sections.T_mm==x(3));
    assert(isscalar(id));
    ids(g) = id;
end
end

function restoreSettings(priorPath,priorThreads)
path(priorPath);
maxNumCompThreads(priorThreads);
end
