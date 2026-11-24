classdef testRegression < matlab.unittest.TestCase
    % TESTREGRESSION Compare simulated FIDs against stored golden baselines.
    %
    %   Each sequence in regressionSequences() is simulated with the tiny
    %   regression simulation options (3x3x3 spatial points, 1024 samples)
    %   and the metabolite FIDs are compared with tests/baseline/*.mat.
    %   Regenerate baselines with generateBaselines() only for deliberate,
    %   physics-changing edits.

    properties (TestParameter)
        sequence = regressionSequences();
    end

    properties (Constant)
        RelTol = 1e-10;
    end

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            oldPath = addpath(genpath(repoRoot));
            testCase.addTeardown(@path, oldPath);
        end
    end

    methods (Test)
        function fidsMatchBaseline(testCase, sequence)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            saveDir = tempname;
            testCase.addTeardown(@() rmdir(saveDir, 's'));

            evalc(['run_simulations_cloud(saveDir, ' ...
                'fullfile(repoRoot, ''seqdef'', [sequence ''.json'']), ' ...
                'fullfile(repoRoot, ''simoptions'', regressionSimOptions()), ' ...
                'fullfile(repoRoot, ''simoptions'', ''metabsets'', ''Cr-CrCH2-H2O-NAA.json''));']);
            actual = collectSimulatedFids(saveDir);

            ref = load(fullfile(repoRoot, 'tests', 'baseline', [sequence '.mat']));
            testCase.verifyEqual(sort(fieldnames(actual)), sort(fieldnames(ref.baseline)), ...
                'Set of simulated metabolites changed.');
            for m = fieldnames(ref.baseline)'
                for o = fieldnames(ref.baseline.(m{1}))'
                    a = actual.(m{1}).(o{1});
                    r = ref.baseline.(m{1}).(o{1});
                    testCase.verifyEqual(size(a), size(r));
                    err = norm(a(:) - r(:)) / norm(r(:));
                    testCase.verifyLessThanOrEqual(err, testCase.RelTol, ...
                        sprintf('%s/%s deviates from baseline (rel. error %.3g)', m{1}, o{1}, err));
                end
            end
        end
    end
end
