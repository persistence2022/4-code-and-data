function run_weighted(dataRoot,work,python)
% Run from a clean MATLAB session with the weighted_search folder on the path.
% Pass full paths to Data and Code, a new work directory, and Python.
assert(isfolder(dataRoot) && isfile(python))
assert(~isfolder(work) && ~isfile(work),'Choose a new output directory.')
mkdir(work)
here=fileparts(mfilename('fullpath'));
prior=maxNumCompThreads; done=onCleanup(@()maxNumCompThreads(prior));
maxNumCompThreads(1);
weighted_trials(dataRoot,work,[],{'a11','a01'},'gradient');
weighted_trials(dataRoot,work,[3 6 24],{'a01','a10','a11'},'unit');
seed_response(work,24);
calculate('assignments.py')
weighted_mechanics(dataRoot,work)
calculate('summarize.py')
    function calculate(name)
        [code,report]=system(sprintf('"%s" -B -X utf8 "%s" "%s" "%s"',python,fullfile(here,name),dataRoot,work));
        assert(code==0,'%s',report)
    end
end
