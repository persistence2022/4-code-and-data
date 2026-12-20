function [root,out]=interaction_setup(root,out)
if nargin<1||isempty(root),root=fullfile(fileparts(mfilename('fullpath')),'..','..','computation');end
if nargin<2||isempty(out),out=fullfile(fileparts(mfilename('fullpath')),'..','rerun_outputs');end
assert(isfolder(root));if ~isfolder(out),mkdir(out);end
addpath(fullfile(root,'code','matlab'));addpath(genpath(fullfile(root,'code','solver')));addpath(fileparts(mfilename('fullpath')),'-begin');maxNumCompThreads(1);
end
