function output = prepare_fields(data_root, output)
if isempty(data_root)
    data_root = fileparts(fileparts(mfilename('fullpath')));
end
assert(~isfolder(output) && ~isfile(output),'Supply a new field directory.')
project = fullfile(data_root,'project');
prev = path;
threads = maxNumCompThreads;
cleanup = onCleanup(@()restore_settings(prev, threads));
maxNumCompThreads(1);
addpath(genpath(fullfile(project,'code')));
addpath(genpath(fullfile(project,'vendor','computation','code')));
addpath(fullfile(project,'vendor','interaction','code'),'-begin');
addpath(fullfile(data_root,'mechanics'),'-begin');
report = structural_fields(project,fullfile(data_root,'results','combinations'),output,[]);
assert(report.Designs==152 && report.Fields==268898);
end
function restore_settings(prev, threads)
path(prev);
maxNumCompThreads(threads);
end
