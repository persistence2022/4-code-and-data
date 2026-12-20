function rotation_fields(assignments, destination)
root = fileparts(fileparts(mfilename('fullpath')));
assert(~isfolder(destination) && ~isfile(destination));
A = readtable(assignments,TextType="string");
assert(height(A)==40 && sum(A.InPair==0)==34);
A = A(A.InPair==0 & A.Status=="pass",:);
A.Mask = A.Choice;
assert(height(A)==11);
mkdir(destination);
writetable(A,fullfile(destination,'section_combinations.csv'));
project = fullfile(root,'project');
prior = path;
threads = maxNumCompThreads;
restore = onCleanup(@() restore_environment(prior,threads));
maxNumCompThreads(1);
addpath(genpath(fullfile(project,'code')));
addpath(genpath(fullfile(project,'vendor','computation','code')));
addpath(fullfile(project,'vendor','interaction','code'),'-begin');
addpath(fullfile(root,'mechanics'),'-begin');
report = structural_fields(project,destination,destination,[]);
assert(report.Designs==height(A) && report.Geometries==3);
end

function restore_environment(prior,threads)
path(prior);
maxNumCompThreads(threads);
end
