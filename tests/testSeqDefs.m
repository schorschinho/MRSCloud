classdef testSeqDefs < matlab.unittest.TestCase
    % TESTSEQDEFS Static consistency checks for every seqdef/*.json file.
    %
    %   These tests do not simulate anything; they catch malformed sequence
    %   definitions (missing fields, inconsistent pulse/pathway counts)
    %   before they crash run_simulations_cloud.

    properties (Constant)
        RequiredFields = {'Bo', 'vendor', 'localization', 'implementation', ...
            'TE', 'pulseOrder', 'cohPWOrder', 'refocWaveform', ...
            'refocDuration', 'flipAngle', 'mega_or_hadam'};
        EditFields = {'editTarget', 'editFreqs', 'editDurations', ...
            'editWaveform', 'editFlipAngle'};
        % Definitions deliberately excluded for now. The PRESS-MRSI
        % simulation cases are unsupported (they lack 'cohPWOrder') and
        % will be fixed/added later. Remove an entry once it is fixed.
        KnownBroken = { ...
            '3T_Philips_PRESS-MRSI_Stock_TE288', ...
            '3T_Philips_PRESS-MRSI_Stock_TE35'};
    end

    properties (TestParameter)
        seqdef = testSeqDefs.listSeqDefs();
    end

    methods (Static)
        function names = listSeqDefs()
            seqdefDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'seqdef');
            files = dir(fullfile(seqdefDir, '*.json'));
            [~, names] = cellfun(@fileparts, {files.name}, 'UniformOutput', false);
        end
    end

    methods (Test)
        function definitionIsConsistent(testCase, seqdef)
            testCase.assumeFalse(ismember(seqdef, testCase.KnownBroken), ...
                'Known-broken sequence definition (see KnownBroken).');

            file = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
                'seqdef', [seqdef '.json']);
            s = jsondecode(fileread(file));

            % Required fields
            for f = testCase.RequiredFields
                testCase.verifyTrue(isfield(s, f{1}), ...
                    sprintf('Missing required field "%s".', f{1}));
            end
            if ~all(isfield(s, testCase.RequiredFields))
                return
            end

            % Timing information: one of pulseTimings / TE1 / TM
            testCase.verifyTrue(isfield(s, 'pulseTimings') || ...
                isfield(s, 'TE1') || isfield(s, 'TM'), ...
                'Need pulseTimings, TE1 or TM.');
            if isfield(s, 'pulseTimings')
                testCase.verifyEqual(numel(s.pulseTimings), numel(s.pulseOrder), ...
                    'pulseTimings must have one entry per pulse.');
            end

            % Coherence pathway: one more entry than pulses
            testCase.verifyEqual(numel(s.cohPWOrder), numel(cellstr(s.pulseOrder)) + 1, ...
                'cohPWOrder must have numel(pulseOrder)+1 entries.');

            % Editing fields present iff the sequence is edited
            isEdited = ismember(upper(s.mega_or_hadam), {'MEGA', 'HERMES', 'HERCULES'});
            hasEditPulses = any(strcmp(cellstr(s.pulseOrder), 'e'));
            testCase.verifyEqual(hasEditPulses, isEdited, ...
                'pulseOrder contains editing pulses iff mega_or_hadam is an editing scheme.');
            if isEdited
                for f = testCase.EditFields
                    testCase.verifyTrue(isfield(s, f{1}) && ~isempty(s.(f{1})), ...
                        sprintf('Edited sequence needs non-empty "%s".', f{1}));
                end
            end

            % HSn pulses are generated at run time (calc_hsn), not read from file
            if contains(s.refocWaveform, 'HSn')
                return
            end

            % Pulse waveform exists in pulses/ (pulses is git-ignored, so
            % skip rather than fail if the folder is absent)
            pulsesDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'pulses');
            testCase.assumeTrue(isfolder(pulsesDir), 'pulses/ folder not available.');
            testCase.verifyTrue(~isempty(dir(fullfile(pulsesDir, '**', s.refocWaveform))), ...
                sprintf('Refocusing waveform %s not found in pulses/.', s.refocWaveform));
        end
    end
end
