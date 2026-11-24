function generateBaselines(seqNames)
% GENERATEBASELINES Create golden reference output for regression tests.
%
%   generateBaselines() runs run_simulations_cloud with the tiny
%   regression-test simulation options for every sequence listed in
%   regressionSequences() and stores the per-metabolite FIDs in
%   tests/baseline/<sequence>.mat.
%
%   generateBaselines(seqNames) only regenerates the named sequences.
%
%   Only run this on code that is known to be correct: it overwrites the
%   reference data that testRegression compares against.

if nargin < 1
    seqNames = regressionSequences();
end
seqNames = cellstr(seqNames);

repoRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(repoRoot));
baselineDir = fullfile(repoRoot, 'tests', 'baseline');
if ~exist(baselineDir, 'dir')
    mkdir(baselineDir);
end

for ii = 1:numel(seqNames)
    fprintf('=== Baseline: %s ===\n', seqNames{ii});
    saveDir = tempname;
    cleanup = onCleanup(@() rmdir(saveDir, 's')); %#ok<NASGU>
    run_simulations_cloud(saveDir, ...
        fullfile(repoRoot, 'seqdef', [seqNames{ii} '.json']), ...
        fullfile(repoRoot, 'simoptions', regressionSimOptions()), ...
        fullfile(repoRoot, 'simoptions', 'metabsets', 'Cr-CrCH2-H2O-NAA.json'));
    baseline = collectSimulatedFids(saveDir); %#ok<NASGU>
    save(fullfile(baselineDir, [seqNames{ii} '.mat']), 'baseline');
    clear cleanup
end
end
