function MRS_opt = loadRefocWaveform(MRS_opt)
% LOADREFOCWAVEFORM Load the refocusing (or STEAM/slice-selective) RF pulse.
%
%   MRS_opt = loadRefocWaveform(MRS_opt) loads the waveform named
%   MRS_opt.refocWaveform (duration MRS_opt.refocDuration ms) from the
%   pulses/ folder, sets pulse-specific properties (time-bandwidth product
%   tbw, peak B1 scaling tw1, time-thickness product tthk, resampling) and
%   returns the FID-A RF structure in MRS_opt.refRF.
%
%   The per-waveform constants below (tw1, tbw, ...) are empirical values
%   taken over unchanged from earlier versions of MRSCloud.
%
%   See also setupSequences, io_loadRFwaveform.

refocWaveform   = MRS_opt.refocWaveform;
refocDuration   = MRS_opt.refocDuration;

% Load refocusing waveform
switch refocWaveform
    case 'gtst1203_sp.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        % refocDuration     = 6.89;
        refRF.tbw = 1.354*refocDuration; %BW50 (kHz) * dur (ms)%1.354
        refRF=rf_resample(refRF,100);
    case {'orig_refoc_mao_100_4.pta', 'orig_refoc_mao_400_4.pta', 'hypsec_500_25600.pta'}
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 4.4;
        %refRF.tbw = 1.31*refocDuration;  %BW50 (kHz) * dur (ms)
    case 'GE_rfa_3.9ms.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 5.2;
        %refRF.tbw = 1.11*refocDuration;  %BW50 (kHz) * dur (ms)
        refRF=rf_resample(refRF,100);
    case 'univ_eddenrefo.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 7.0;
        %refRF.tbw = 1.342*refocDuration; %BW50 (kHz) * dur (ms)
    case 'Philips_GOIA_WURST_100pts.mat'
        load Philips_GOIA_WURST_100pts.mat;
        refRF           = Sweep2;
        refRF.tw1       = 4; % increase to w1max = 1 kHz per conversation with Jamie
    case 'GE_GOIA_WURST'
        load GE_GOIA_WURST_100pts.mat;
        refRF      = Sweep_GE_100;
%         refocDuration      = 4.5; % (ms)
%         BW         = 10; % (kHz)
%         refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
%         refRF.f0   = 0;
%         refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
          refRF.tw1  = 2.8739;
          refRF.tthk =  MRS_opt.thkX*(refocDuration/1000);
    case 'FOCI.nmrw'
        refRF      = io_loadRFwaveform(refocWaveform,'ref', 0);
    case 'orig_spredrex.pta'
        % For STEAM
        refRF      = io_loadRFwaveform(refocWaveform,'exc', 0, 0.85);
    case 'GE_WURST_GOIA.txt'
        refRF = io_loadRFwaveform(refocWaveform, 'inv', 0, 0);
%         refocDuration      = 4.5; % (ms)
%         BW         = 10; % (kHz)
%         refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
%         refRF.f0   = 0;
%         refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
          refRF.tw1  = 25;
          refRF.tthk =  MRS_opt.thkX*(refocDuration/1000);
    otherwise
        if contains(refocWaveform, 'HSn')
            % Calculate dynamically - To Do: introduce N and R parameters
            [amp, pm]  = calc_hsn(refocDuration, 100, 1, 20);
            refRF.waveform(:,1) = pm;
            refRF.waveform(:,2) = amp;
            refRF.waveform(:,3) = ones(size(pm));
            refRF.type      = 'ref';
            refRF.isGM      = 0;
            refRF.tbw       = 20;
            refRF.tw1       = 12.4141;
        else
            error("Refocusing waveform %s not recognized! Check json", refocWaveform)
        end
end
MRS_opt.refRF       = refRF;
end
