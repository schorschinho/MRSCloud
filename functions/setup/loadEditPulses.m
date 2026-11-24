function MRS_opt = loadEditPulses(MRS_opt)
% LOADEDITPULSES Load the editing pulses and shift them to their frequencies.
%
%   MRS_opt = loadEditPulses(MRS_opt) loads the editing pulse waveforms of a
%   MEGA (2 pulses), HERMES or HERCULES (4 pulses) experiment, applies the
%   frequency offset (editFreqs relative to centreFreq) and stores them in
%   MRS_opt.editRF. Nothing happens for UnEdited sequences.
%
%   See also setupSequences, rf_freqshift.

gamma           = MRS_opt.gamma;
Bo              = MRS_opt.Bo;
centreFreq      = MRS_opt.centreFreq;
if find(strcmpi(MRS_opt.seq, ["MEGA", "HERMES", "HERCULES"]))
    editWaveform    = MRS_opt.editWaveform;      % Editing pulse waveforms
    editFreqs       = MRS_opt.editFreqs;         % Editing pulse frequencies (in ppm)
    editDurations   = MRS_opt.editDurations;     % Editing pulses durations (in ms)
end

% Load editing pulse waveforms and shift editing pulses to their
% frequencies
if strcmp(MRS_opt.seq, 'HERCULES')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    editRF{3}             = io_loadRFwaveform(editWaveform{3},'inv',0);
    editRF{4}             = io_loadRFwaveform(editWaveform{4},'inv',0);
    editRF{3}.tw1         = 1.8107;
    editRF{4}.tw1         = 1.8107;
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);  
    MRS_opt.editRF{3}   = rf_freqshift(editRF{3},editDurations(3),(centreFreq-editFreqs(3))*Bo*gamma/1e6);  
    MRS_opt.editRF{4}   = rf_freqshift(editRF{4},editDurations(4),(centreFreq-editFreqs(4))*Bo*gamma/1e6);
elseif strcmp(MRS_opt.seq, 'HERMES')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    editRF{3}             = io_loadRFwaveform(editWaveform{3},'inv',0);
    editRF{3}.tw1         = editRF{2}.tw1*2;
    editRF{4}             = io_loadRFwaveform(editWaveform{4},'inv',0);
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);  
    MRS_opt.editRF{3}   = rf_freqshift(editRF{3},editDurations(3),(centreFreq-editFreqs(3))*Bo*gamma/1e6);  
    MRS_opt.editRF{4}   = rf_freqshift(editRF{4},editDurations(4),(centreFreq-editFreqs(4))*Bo*gamma/1e6);
elseif strcmp(MRS_opt.seq, 'MEGA')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);
end
end
