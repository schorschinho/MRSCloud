classdef testRunnerOutputs < matlab.unittest.TestCase
    % TESTRUNNEROUTPUTS Compare the basis sets written by the full runner.
    %
    %   testRegression checks the simulated FIDs; this class checks what
    %   run_simulations_cloud does with them: the LCModel .BASIS files
    %   (exact text) and the Osprey BASIS structure (numerical fields with a
    %   relative tolerance, everything else exactly), for the cases in
    %   runnerCases(). Baselines: tests/baseline_runner/.

    properties (TestParameter)
        runnerCase = testRunnerOutputs.caseParameters();
    end

    properties (Constant)
        RelTol = 1e-10;
    end

    methods (Static)
        function p = caseParameters()
            % Test parameters named after the cases (index into runnerCases()).
            names = matlab.lang.makeValidName(strcat('c_', {runnerCases().name}));
            p = cell2struct(num2cell(1:numel(names)), names, 2);
        end
    end

    methods (Test)
        function basisSetsMatchBaseline(testCase, runnerCase)
            c = runnerCases();
            c = c(runnerCase);
            ref = load(fullfile(fileparts(mfilename('fullpath')), 'baseline_runner', c.file));
            ref = ref.baseline;

            actual = captureRunnerOutputs(c.name, c.mm, c.simopts);

            % LCModel .BASIS files: same files, same text
            testCase.verifyEqual(sort(fieldnames(actual.basisFiles)), ...
                sort(fieldnames(ref.basisFiles)), 'Set of .BASIS files changed.');
            for f = fieldnames(ref.basisFiles)'
                if isfield(actual.basisFiles, f{1})
                    testCase.verifyEqual(actual.basisFiles.(f{1}), ref.basisFiles.(f{1}), ...
                        sprintf('%s changed', f{1}));
                end
            end

            % Osprey basis: compare field by field
            a = actual.basisMat.BASIS;
            r = ref.basisMat.BASIS;
            testCase.verifyEqual(sort(fieldnames(a)), sort(fieldnames(r)), ...
                'Fields of the Osprey basis structure changed.');
            for f = fieldnames(r)'
                if ~isfield(a, f{1}), continue, end
                if isnumeric(r.(f{1})) && ~isempty(r.(f{1}))
                    testCase.verifyEqual(a.(f{1}), r.(f{1}), 'RelTol', testCase.RelTol, ...
                        sprintf('BASIS.%s changed', f{1}));
                else
                    testCase.verifyEqual(a.(f{1}), r.(f{1}), sprintf('BASIS.%s changed', f{1}));
                end
            end
        end
    end
end
