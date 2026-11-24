function generateRunnerBaselines(caseNames)
% GENERATERUNNERBASELINES Create golden basis-set outputs of the runner.
%
%   generateRunnerBaselines() stores, for every case in runnerCases(), the
%   LCModel .BASIS texts and the Osprey basis structure produced by
%   run_simulations_cloud in tests/baseline_runner/<name>.mat.
%   generateRunnerBaselines(names) only regenerates the named cases.
%
%   Only run this on code that is known to be correct; it overwrites the
%   reference data testRunnerOutputs compares against.
%
%   See also captureRunnerOutputs, testRunnerOutputs.

cases = runnerCases();
if nargin > 0
    cases = cases(ismember({cases.name}, cellstr(caseNames)));
end
outDir = fullfile(fileparts(mfilename('fullpath')), 'baseline_runner');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end
for k = 1:numel(cases)
    fprintf('=== Runner baseline: %s ===\n', cases(k).name);
    outputs = captureRunnerOutputs(cases(k).name, cases(k).mm, cases(k).simopts);
    baseline = rmfield(outputs, 'log'); %#ok<NASGU>
    save(fullfile(outDir, cases(k).file), 'baseline');
end
end
