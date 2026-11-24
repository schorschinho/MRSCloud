classdef testTimings < matlab.unittest.TestCase
    % TESTTIMINGS Unit tests of computeTimings (pulse timings and delays).
    %
    %   computeTimings turns the timing information of a sequence definition
    %   (pulseTimings, TE1 or TM) into taus (time between pulse phase
    %   centres), delays (free evolution between the end of one pulse and the
    %   start of the next) and the sub-echo times. No simulation is run, so
    %   these tests take seconds.

    properties (TestParameter)
        seqdef = testSeqDefs.listSeqDefs();
    end

    properties (Constant)
        AbsTol = 1e-9;
    end

    methods (TestClassSetup)
        function addRepoToPath(testCase)
            repoRoot = fileparts(fileparts(mfilename('fullpath')));
            oldPath = addpath(genpath(repoRoot));
            testCase.addTeardown(@path, oldPath);
        end
    end

    methods (Static)
        function opt = baseOptions(seq, localization, TE, refocDuration)
            % Minimal MRS_opt for computeTimings.
            opt.seq            = seq;
            opt.localization   = localization;
            opt.implementation = 'Stock';
            opt.TE             = TE;
            opt.refocDuration  = refocDuration;
        end
    end

    methods (Test)
        function pressFromFirstEchoTime(testCase)
            % PRESS: 90 - TE1/2 - 180 - (TE1/2 + TE2/2) - 180 - TE2/2 - readout
            opt = testTimings.baseOptions('UnEdited', 'PRESS', 35, 6.89);
            opt.TE1 = 16.3;
            opt = computeTimings(opt);
            TE2 = 35 - 16.3;
            testCase.verifyEqual(opt.taus, [16.3/2, 16.3/2 + TE2/2, TE2/2], 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(opt.delays, opt.taus - [6.89/2, 6.89, 6.89/2], 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(opt.subTEs, [16.3, TE2], 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(sum(opt.delays) + 2*6.89, 35, 'AbsTol', testCase.AbsTol);
        end

        function steamUsesMixingTime(testCase)
            % STEAM: 90 - TE/2 - 90 - TM - 90 - TE/2 - readout
            opt = testTimings.baseOptions('UnEdited', 'STEAM', 9, 7.13);
            opt.TM  = 16;
            opt.TE1 = 9;
            opt = computeTimings(opt);
            testCase.verifyEqual(opt.taus, [4.5, 16, 4.5], 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(opt.delays, [4.5 - 7.13/2, 16 - 7.13, 4.5 - 7.13/2], 'AbsTol', testCase.AbsTol);
        end

        function pressFromPulseTimings(testCase)
            % Phase centres of the two refocusing pulses given explicitly.
            opt = testTimings.baseOptions('UnEdited', 'PRESS', 40, 6);
            opt.pulseTimings = [10 30];
            opt = computeTimings(opt);
            testCase.verifyEqual(opt.taus, [10 20 10], 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(opt.delays, [10-3, 20-6, 10-3], 'AbsTol', testCase.AbsTol);
        end

        function megaPressSplitsEchoAroundEditingPulses(testCase)
            % MEGA-PRESS: refoc - edit - refoc - edit; delays use the longest
            % editing pulse.
            opt = testTimings.baseOptions('MEGA', 'PRESS', 68, 4.4);
            opt.TE1 = 15;
            opt.editDurations = [14 14];
            opt = computeTimings(opt);
            testCase.verifyEqual(sum(opt.taus), 68, 'AbsTol', testCase.AbsTol);
            testCase.verifyEqual(numel(opt.delays), 5);
            testCase.verifyEqual(sum(opt.delays) + 2*4.4 + 2*14, 68, 'AbsTol', testCase.AbsTol);
        end

        function pulseThatDoesNotFitIsAnError(testCase)
            % TE1 shorter than the refocusing pulse leaves a negative delay.
            opt = testTimings.baseOptions('UnEdited', 'PRESS', 10, 6.89);
            opt.TE1 = 4;
            testCase.verifyError(@() computeTimings(opt), ?MException);
        end

        function everySequenceDefinitionHasConsistentTimings(testCase, seqdef)
            % Data-driven invariants for every definition in seqdef/:
            %   * one delay per tau, no negative delays;
            %   * the taus add up to the echo time (TE + TM for STEAM);
            %   * delays plus pulse durations add up to the same time.
            testCase.assumeFalse(ismember(seqdef, testSeqDefs.KnownBroken), ...
                'Known-broken sequence definition (see testSeqDefs.KnownBroken).');
            file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'seqdef', [seqdef '.json']);
            opt = parseSequenceDefinition(loadjson(file));
            opt = computeTimings(opt);

            total = opt.TE;
            if isfield(opt, 'TM')
                total = opt.TE + opt.TM;
            end
            pulseOrder = cellstr(opt.pulseOrder);
            nRefoc = sum(strcmp(pulseOrder, 'r'));
            nEdit  = sum(strcmp(pulseOrder, 'e'));
            maxEdit = 0;
            if nEdit > 0
                maxEdit = max(opt.editDurations);
            end

            testCase.verifyEqual(numel(opt.delays), numel(opt.taus), 'One delay per tau expected.');
            testCase.verifyGreaterThanOrEqual(min(opt.delays), -testCase.AbsTol, ...
                sprintf('Negative delay(s): %s', mat2str(opt.delays, 4)));
            testCase.verifyEqual(sum(opt.taus), total, 'AbsTol', 1e-6, 'taus do not add up to the echo time.');
            testCase.verifyEqual(sum(opt.delays) + nRefoc*opt.refocDuration + nEdit*maxEdit, total, ...
                'AbsTol', 1e-6, 'delays and pulse durations do not add up to the echo time.');
        end
    end
end
