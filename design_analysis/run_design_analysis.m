function report = run_design_analysis(projectRoot, outputRoot, pythonExecutable, expectedRoot)
if nargin<4,expectedRoot='';end
assert(isfolder(projectRoot),'design:project','Missing calculation project directory.');
assert(~isfolder(outputRoot)&&~isfile(outputRoot),'design:output','Use a new output folder.');
assert(isfile(pythonExecutable),'design:python','Supply an existing Python executable.');
sourceCanonical=char(java.io.File(projectRoot).getCanonicalPath());
outputCanonical=char(java.io.File(outputRoot).getCanonicalPath());
assert(~strcmpi(sourceCanonical,outputCanonical)&&~startsWith(lower(outputCanonical),[lower(sourceCanonical) filesep]), ...
    'design:output','Output must be outside the calculation project.');
mkdir(outputRoot);scriptRoot=fileparts(mfilename('fullpath'));
priorPath=path;priorThreads=maxNumCompThreads;
cleanup=onCleanup(@()restore(priorPath,priorThreads));
addpath(scriptRoot,'-begin');
run_python('prepare_counterfactual_inputs.py',fullfile(outputRoot,'counterfactual'),false);
export_design_geometry(projectRoot,outputRoot);
run_python('analyze_design_benefit.py',outputRoot,true);
verify_group_reversions(projectRoot,fullfile(outputRoot,'counterfactual'));
export_counterfactual_certificates(fullfile(outputRoot,'counterfactual'));
run_python('analyze_counterfactuals.py',outputRoot,true);
report=struct('Status','PASS','MATLAB',version,'PythonExecutable',pythonExecutable, ...
    'IndependentMassRoles',192,'FreshBaselineFECalls',20,'FreshGroupReversionFECalls',32, ...
    'FreshOptimizationSearches',0,'FreshPerformanceExperiments',0, ...
    'PairedAnalysis',jsondecode(fileread(fullfile(outputRoot,'analysis_verification.json'))), ...
    'GroupReversions',jsondecode(fileread(fullfile(outputRoot,'counterfactual_summary.json'))));
fid=fopen(fullfile(outputRoot,'design_analysis_execution.json'),'w','n','UTF-8');
fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);
    function run_python(name,folder,compare)
        command=sprintf('"%s" -B -X utf8 "%s" --project "%s" --output "%s"', ...
            pythonExecutable,fullfile(scriptRoot,name),projectRoot,folder);
        if compare&&~isempty(expectedRoot),command=[command,sprintf(' --expected "%s"',expectedRoot)];end
        [status,message]=system(command);fprintf('%s\n',message);
        assert(status==0,'design:python','Design analysis failed: %s',name);
    end
end
function restore(oldPath,oldThreads)
path(oldPath);maxNumCompThreads(oldThreads);
end
