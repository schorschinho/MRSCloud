classdef testPhysics < matlab.unittest.TestCase
    % TESTPHYSICS Sanity checks on the stored baseline FIDs.
    %
    %   These tests do not run any simulation. They load the golden FIDs in
    %   tests/baseline/ (generated with regressionSimOptions(): 3 T, 2000 Hz
    %   spectral width, 1024 points, 4.65 ppm at the centre of the spectral
    %   window) and check basic MR physics, so that a regression test
    %   failure can be told apart from a baseline that was wrong to begin
    %   with.

    properties (Constant)
        Bo        = 3;       % field strength in T used by the baselines
        SW        = 2000;    % spectral width in Hz
        N         = 1024;    % number of time-domain points
        CentrePpm = 4.65;    % ppm at the centre of the spectral window
        PpmTol    = 0.05;    % allowed deviation of a peak position (ppm)
    end

    properties (TestParameter)
        % Singlet {metabolite, expected chemical shift in ppm}
        singlet = {'NAA', 'Cr', 'H2O', 'CrCH2'};
        unedited = {'3T_Philips_PRESS_Stock_TE35', ...
                    '3T_Philips_STEAM_Stock_TE9TM16', ...
                    '3T_Philips_sLASER_JHU_TE30'};
        mega = {'3T_Philips_MEGA-PRESS-GABA_JHU_TE68', ...
                '3T_Siemens_MEGA-sLASER_GABA_CMRR_TE68'};
    end

    methods (Static)
        function ppm = expectedShift(metab)
            shifts = struct('NAA', 2.008, 'Cr', 3.027, 'H2O', 4.68, 'CrCH2', 3.913);
            ppm = shifts.(metab);
        end

        function baseline = loadBaseline(name)
            f = fullfile(fileparts(mfilename('fullpath')), 'baseline', [name '.mat']);
            S = load(f);
            baseline = S.baseline;
        end
    end

    methods
        function ppm = peakPosition(testCase, fid)
            % Chemical shift (ppm) of the largest real-part peak.
            spec  = fftshift(fft(fid(:)));
            axisP = linspace(-testCase.SW/2, testCase.SW/2, testCase.N)' ...
                    / (testCase.Bo * 42.577) + testCase.CentrePpm;
            [~, idx] = max(abs(real(spec)));
            ppm = axisP(idx);
        end
    end

    methods (Test)
        function fidsAreFiniteAndDecay(testCase, unedited)
            % Every FID is finite, non-zero and decays over the acquisition.
            baseline = testCase.loadBaseline(unedited);
            for m = fieldnames(baseline)'
                fid = baseline.(m{1}).outA;
                testCase.verifyTrue(all(isfinite(fid)), [m{1} ': non-finite values']);
                testCase.verifyGreaterThan(norm(fid), 0, [m{1} ': all-zero FID']);
                % 1 Hz line broadening over N/SW = 0.512 s gives
                % exp(-pi*1*0.512) ~ 0.2 for a singlet, so 0.35 leaves margin.
                testCase.verifyLessThan(abs(fid(end)), 0.35 * max(abs(fid)), ...
                    [m{1} ': FID does not decay']);
            end
        end

        function singletsAtExpectedShift(testCase, unedited, singlet)
            % The dominant peak of a singlet metabolite is where it should be.
            baseline = testCase.loadBaseline(unedited);
            ppm = testCase.peakPosition(baseline.(singlet).outA);
            testCase.verifyEqual(ppm, testCase.expectedShift(singlet), ...
                'AbsTol', testCase.PpmTol, ...
                sprintf('%s peak at %.3f ppm', singlet, ppm));
        end

        function editingLeavesUncoupledSignalsUntouched(testCase, mega)
            % Editing at 1.9 ppm must not change Cr (3.03 ppm) or water,
            % but must change NAA (2.01 ppm lies within the editing band).
            baseline = testCase.loadBaseline(mega);
            relDiff = @(m) norm(baseline.(m).outB - baseline.(m).outA) ...
                         / norm(baseline.(m).outA);
            testCase.verifyLessThan(relDiff('Cr'),  0.02, 'Cr changed by editing pulse');
            testCase.verifyLessThan(relDiff('H2O'), 0.02, 'H2O changed by editing pulse');
            testCase.verifyGreaterThan(relDiff('NAA'), 0.1, 'NAA not affected by editing pulse');
        end

        function editedSequencesHaveExpectedSubspectra(testCase)
            % MEGA -> 2 sub-spectra, HERMES/HERCULES -> 4.
            expected = { ...
                '3T_Philips_MEGA-PRESS-GABA_JHU_TE68',           2; ...
                '3T_Philips_HERMES-PRESS-GABA-GSH_JHU_TE80',     4; ...
                '3T_Philips_HERCULES-PRESS-GABA-GSH_JHU_TE80',   4; ...
                '3T_Philips_HERCULES-sLASER_GABA-GSH_JHU_TE80',  4; ...
                '3T_Siemens_MEGA-sLASER_GABA_CMRR_TE68',         2};
            for k = 1:size(expected, 1)
                baseline = testCase.loadBaseline(expected{k, 1});
                testCase.verifyEqual(numel(fieldnames(baseline.Cr)), expected{k, 2}, ...
                    [expected{k, 1} ': wrong number of sub-spectra']);
            end
        end
    end
end
