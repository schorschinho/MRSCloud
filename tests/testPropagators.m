classdef testPropagators < matlab.unittest.TestCase
    % TESTPROPAGATORS Unit tests of apply_propagator and its named wrappers.
    %
    %   Uses a small hand-made two-part "spin system" (random Hermitian density
    %   matrices and random unitary propagators), so no simulation is needed.

    properties (TestParameter)
        wrapper = {'apply_propagator_refoc', 'apply_propagator_exc', 'apply_propagator_edit'};
    end

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            oldPath = addpath(genpath(repoRoot));
            testCase.addTeardown(@path, oldPath);
        end
    end

    methods (Static)
        function [d, H, Q] = randomSystem()
            rng(1);
            sizes = [4 8];                         % two parts of the spin system
            H = struct('nspins', {2, 3});
            d = cell(1, 2);
            Q = cell(1, 2);
            for n = 1:2
                A = randn(sizes(n)) + 1i*randn(sizes(n));
                d{n} = A + A';                     % Hermitian density matrix
                Q{n} = expm(1i*(A + A'));          % unitary propagator
            end
        end
    end

    methods (Test)
        function appliesQdaggerDQ(testCase)
            [d, H, Q] = testPropagators.randomSystem();
            out = apply_propagator(d, H, Q);
            for n = 1:2
                testCase.verifyEqual(out{n}, Q{n}' * d{n} * Q{n}, 'AbsTol', 1e-12);
            end
        end

        function identityPropagatorLeavesDensityMatrixUnchanged(testCase)
            [d, H] = testPropagators.randomSystem();
            Q = {eye(4), eye(8)};
            out = apply_propagator(d, H, Q);
            for n = 1:2
                testCase.verifyEqual(out{n}, d{n}, 'AbsTol', 1e-14);
            end
        end

        function unitaryPropagatorPreservesTraceAndNorm(testCase)
            [d, H, Q] = testPropagators.randomSystem();
            out = apply_propagator(d, H, Q);
            for n = 1:2
                testCase.verifyEqual(trace(out{n}), trace(d{n}), 'AbsTol', 1e-10);
                testCase.verifyEqual(norm(out{n}, 'fro'), norm(d{n}, 'fro'), 'RelTol', 1e-12);
            end
        end

        function wrappersGiveSameResultAsGenericFunction(testCase, wrapper)
            [d, H, Q] = testPropagators.randomSystem();
            expected = apply_propagator(d, H, Q);
            actual = feval(wrapper, d, H, Q);
            testCase.verifyEqual(actual, expected);
        end
    end
end
