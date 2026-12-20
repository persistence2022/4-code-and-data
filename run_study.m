function report=run_study(options)
if nargin<1,options=struct();end
config=study_config();
names=fieldnames(options);
for i=1:numel(names)
 assert(isfield(config,names{i}),'study:option','Unknown option: %s',names{i});
 config.(names{i})=options.(names{i});
end
assert(~verLessThan('matlab','24.2'),'study:matlab','MATLAB R2024b or newer is required.');
assert(isfile(config.PythonExecutable),'study:python','Supply PythonExecutable as an absolute executable path.');
root=fileparts(mfilename('fullpath'));
assert(strlength(string(config.OutputRoot))>0,'study:output','Supply a new OutputRoot directory.');
output=char(java.io.File(config.OutputRoot).getCanonicalPath());
assert(~isfolder(output)&&~isfile(output),'study:output','OutputRoot must be a new directory.');
assert(~startsWith(lower(output),[lower(root),filesep]),'study:output','OutputRoot must be outside the supplied package.');
mkdir(output);runtime=fullfile(output,'project');copyfile(fullfile(root,'project'),runtime);
oldPath=path;oldThreads=maxNumCompThreads;
cleanup=onCleanup(@()restore_environment(oldPath,oldThreads));
addpath(genpath(fullfile(runtime,'code')));
addpath(genpath(fullfile(runtime,'vendor','computation','code')));
addpath(fullfile(runtime,'vendor','interaction','code'),'-begin');
addpath(fullfile(root,'design_analysis'),'-begin');
addpath(fullfile(root,'mechanics'),'-begin');
maxNumCompThreads(1);
if ispc&&config.CPUAffinityMask>0
 process=System.Diagnostics.Process.GetCurrentProcess();
 priorMask=process.ProcessorAffinity;
 restoreAffinity=onCleanup(@()reset_affinity(process,priorMask));
 process.ProcessorAffinity=System.IntPtr(config.CPUAffinityMask);
end
diary(fullfile(output,'execution.log'));timer=tic;
report=struct('Status','RUNNING','MATLAB',version,'Mode',config.Mode);
try
 switch lower(config.Mode)
 case 'numeric'
  execute_python(fullfile(runtime,'code','validation','independent_validate.py'));
  run_analytic_regression(runtime);
  export_matlab_validation(runtime);
  execute_python(fullfile(runtime,'code','validation','audit_matlab_exports.py'));
  report.Kernel=validate_kernel_equivalence(runtime);
  script=fullfile(runtime,'code','continuous','independent_mechanisms.py');
  [status,message]=system(sprintf('"%s" -B -X utf8 "%s"',config.PythonExecutable,script));
  fprintf('%s\n',message);assert(status==0,'study:mechanisms','Independent mechanism reconstruction failed.');
  report.RayRoots=validate_ray_roots(runtime);
  report.Direction=validate_direction_certificates(runtime);
  report.Design=run_design_analysis(runtime,fullfile(output,'design'),config.PythonExecutable,fullfile(root,'results','design'));
 case 'fields'
  report.ActionFields=reconstruct_fields(runtime,output);
  inputs=fullfile(runtime,'input','fields_unique.json');
  folder=fullfile(output,'rotations');
  python_task('angular_enclosures.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('endpoint_equality.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('direct_check.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('all_angles.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('rotation_cover.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('recheck_rotation.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('summarize.py',sprintf('--rotations "%s"',folder));
  for suffix={'',' --margin'}
   python_task('rotation_windows.py',sprintf('--input "%s" --output "%s" --workers %d%s',inputs,folder,config.WindowWorkers,suffix{1}));
  end
  python_task('window_profile.py',sprintf('--input "%s" --output "%s"',inputs,folder));
  python_task('moment_scale.py',sprintf('--input "%s" --output "%s" --releases "%s"',inputs,folder,fullfile(output,'field_releases.csv')));
 case 'mechanisms'
  baseline_mechanisms(runtime,'full');
  baseline_mechanism_convergence(runtime);
  continuous_mechanisms(runtime,'all');
  continuous_mechanism_direction_certificates(runtime);
  execute_python(fullfile(runtime,'code','continuous','independent_mechanisms.py'));
 case 'common'
  report.Reconstruction=baseline_structure("common9",struct('PinLogicalProcessor',-1,'Resume',false));
 case 'stopping'
  params=struct('PinLogicalProcessor',-1,'Resume',false);
  report.Stopping=baseline_structure("benchmark",params);
  report.Cascade=baseline_integration("benchmark",params);
 case 'statistics'
  python_task('recompute_timings.py',sprintf('--project "%s" --output "%s"',runtime,output));
 case 'combinations'
  report.Combinations=enumerate_sections(runtime,fullfile(output,'combinations'),config.CaseIndices);
  if isempty(config.CaseIndices)
   python_task('summarize.py',sprintf('--combinations "%s"',fullfile(output,'combinations')));
  end
 case 'towers'
  inputs=fullfile(root,'results','combinations');dest=fullfile(output,'towers');
  temporary=fullfile(output,'member_fields');
  report.AllMembers=structural_fields(runtime,inputs,temporary,config.CaseIndices);
  python_task('tower_radius.py',sprintf('--input "%s" --output "%s" --study "%s" --workers %d',temporary,dest,inputs,config.WindowWorkers));
  if isempty(config.CaseIndices)
   python_task('tower_check.py',sprintf('--input "%s" --output "%s" --root "%s"',temporary,dest,root));
   python_task('contact_paths.py',sprintf('--input "%s" --output "%s" --root "%s"',temporary,dest,root));
   python_task('frontier.py',sprintf('--output "%s" --root "%s"',dest,root));
  end
 case 'ordered'
  report.Ordered=ordered_pairs(runtime,fullfile(output,'ordered'),config.CaseIndices);
  if isempty(config.CaseIndices)
   python_task('structural_contrasts.py',sprintf('--project "%s" --ordered "%s" --output "%s"',runtime,fullfile(output,'ordered'),fullfile(output,'structural_contrasts')));
   portable_verify_exact_template_bootstrap(fullfile(runtime,'vendor','computation','data','derived','response_tables'),fullfile(output,'structural_contrasts'));
  end
 case 'refinement'
  inputs=fullfile(root,'results','combinations');dest=fullfile(output,'refinement');
  report.Refined=refine_sections(runtime,inputs,dest);
  python_task('damage_check.py',sprintf('--combinations "%s" --output "%s"',inputs,dest));
  python_task('strength_decisions.py',sprintf('--root "%s" --output "%s"',root,dest));
 case 'timing'
  source=fullfile(root,'project','results','continuous','kernel');
  movefile(fullfile(runtime,'results','continuous','kernel'),fullfile(output,'reference_kernel'));
  report.Timing=continuous_kernel_benchmark(runtime,'all');
  python_task('compare_kernel.py',sprintf('--project "%s" --output "%s" --reference "%s"',runtime,output,source));
 case 'optimization'
  base=fullfile(runtime,'vendor','computation');
  cfg=jsondecode(fileread(fullfile(base,'config','run_config.json')));
  results=fullfile(output,'optimization');logs=fullfile(output,'optimization_execution');mkdir(results);mkdir(logs);
  report.Optimization=clean_fresh_solver(base,'solve',results,config.CaseIndices,config.Arms,cfg,logs);
  report.Comparison=match_search(runtime,results);
 otherwise
  error('study:mode','Mode must be numeric, fields, mechanisms, common, combinations, towers, timing, statistics, ordered, refinement, stopping or optimization.');
 end
 report.Status='PASS';report.ElapsedSeconds=toc(timer);
 fid=fopen(fullfile(output,'execution.json'),'w','n','UTF-8');
 fwrite(fid,jsonencode(report,PrettyPrint=true),'char');fclose(fid);diary('off');
catch err
 diary('off');rethrow(err);
end
fprintf('STUDY %s | %s\n',report.Status,output);
 function python_task(filename,args)
  [status,message]=system(sprintf('"%s" -B -X utf8 "%s" %s',config.PythonExecutable,fullfile(root,'mechanics',filename),args));
  fprintf('%s\n',message);assert(status==0,'study:python','Analysis failed: %s',filename);
 end
 function execute_python(script)
  [status,message]=system(sprintf('"%s" -B -X utf8 "%s"',config.PythonExecutable,script));
  fprintf('%s\n',message);assert(status==0,'study:python','Numerical analysis failed: %s',script);
 end
end
function restore_environment(previousPath,previousThreads)
path(previousPath);maxNumCompThreads(previousThreads);
end

function reset_affinity(process,priorMask)
process.ProcessorAffinity=priorMask;
end
