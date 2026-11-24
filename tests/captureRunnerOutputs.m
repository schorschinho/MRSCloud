function outputs = captureRunnerOutputs(seqName, mmName, simOptsName)
% CAPTURERUNNEROUTPUTS Run the full runner and collect its basis-set files.
%
%   outputs = captureRunnerOutputs(seqName) runs run_simulations_cloud with
%   the regression-test simulation options for the sequence definition
%   seqDef/<seqName>.json in a temporary folder and returns
%       outputs.basisFiles  struct: LCModel .BASIS file name (made a valid
%                           field name) -> file text
%       outputs.basisMat    contents of the Osprey BASIS_*.mat file
%       outputs.log         command window output of the run
%   The output folder is deleted again. Plots and the zip archive are not
%   captured, since they are not reproducible byte by byte.
%
%   outputs = captureRunnerOutputs(seqName, mmName) additionally passes the
%   macromolecule definition mm_library/<mmName>.json, and
%   captureRunnerOutputs(seqName, mmName, simOptsName) uses the simulation
%   options file simoptions/<simOptsName> instead of the regression default
%   (a measured MM function needs matching sampling, here 8192 points).
%
%   See also generateRunnerBaselines, testRunnerOutputs.

repoRoot = fileparts(fileparts(mfilename('fullpath')));
oldPath = addpath(genpath(repoRoot));
restorePath = onCleanup(@() path(oldPath));
if nargin < 3 || isempty(simOptsName)
    simOptsName = regressionSimOptions();
end

saveDir = tempname;
restoreDir = onCleanup(@() rmdir(saveDir, 's'));

args = {saveDir, ...
    fullfile(repoRoot, 'seqdef', [seqName '.json']), ...
    fullfile(repoRoot, 'simoptions', simOptsName), ...
    fullfile(repoRoot, 'simoptions', 'metabsets', 'Cr-CrCH2-H2O-NAA.json')};
if nargin > 1 && ~isempty(mmName)
    args{end+1} = fullfile(repoRoot, 'mm_library', [mmName '.json']);
end
outputs.log = evalc('run_simulations_cloud(args{:});');

% LCModel .BASIS files (text)
files = dir(fullfile(saveDir, '*.BASIS'));
outputs.basisFiles = struct();
for k = 1:numel(files)
    outputs.basisFiles.(matlab.lang.makeValidName(files(k).name)) = ...
        fileread(fullfile(files(k).folder, files(k).name));
end

% Osprey basis set (.mat)
matFile = dir(fullfile(saveDir, 'BASIS_*.mat'));
assert(numel(matFile) == 1, 'Expected exactly one BASIS_*.mat file, found %d.', numel(matFile));
S = load(fullfile(matFile.folder, matFile.name));
outputs.basisMat = S;
end
