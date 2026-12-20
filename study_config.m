function config=study_config()
config=struct('Mode','numeric','PythonExecutable',getenv('STUDY_PYTHON'), ...
 'OutputRoot','','CPUAffinityMask',0,'WindowWorkers',4,'CaseIndices',[],'Arms',{{'a00','a01','a10','a11'}});
end
