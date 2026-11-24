function MRS_opt = parseSequenceDefinition(seqDef)
% PARSESEQUENCEDEFINITION Turn a sequence definition (JSON) into MRS_opt.
%
%   MRS_opt = parseSequenceDefinition(seqDef) copies the fields of the
%   structure read from a seqdef/*.json file into the flat MRS_opt structure
%   used by setupSequences and sim_signals, and checks that the timing
%   information is complete. For edited sequences (MEGA, HERMES, HERCULES) a
%   single editing waveform, duration or flip angle is repeated for all
%   sub-experiments (2 for MEGA, 4 otherwise).
%
%   See also run_simulations_cloud, parseSimOptions, broadcastToN.

MRS_opt.Bo              = seqDef.Bo;              % Field strength in Tesla
MRS_opt.vendor          = seqDef.vendor;          % Options: GE/Philips/Siemens/Universal_Philips/Universal_Siemens
MRS_opt.localization    = seqDef.localization;    % Options: PRESS/sLASER/STEAM/PRESS-MRSI
MRS_opt.implementation  = seqDef.implementation;  % Where does this sequence come from?
MRS_opt.seq             = seqDef.mega_or_hadam;   % Options: UnEdited/MEGA/HERMES/HERCULES
MRS_opt.TE              = seqDef.TE;              % Echo time

% Timing: exact pulse timings (specifying the phase centers of the pulses),
% the time of the first echo (TE1), or the mixing time (TM, STEAM)
if isfield(seqDef, 'pulseTimings')
    MRS_opt.pulseTimings = seqDef.pulseTimings;
elseif isfield(seqDef, 'TE1')
    MRS_opt.TE1 = seqDef.TE1;
elseif isfield(seqDef, 'TM')                      % If TM is provided, TE1 = TE
    MRS_opt.TM  = seqDef.TM;
    MRS_opt.TE1 = seqDef.TE;
else
    error('Sequence definition needs to contain a vector of pulse timings (pulseTimings), mixing time (TM) or first sub-echo time (TE1)');
end

MRS_opt.pulseOrder      = seqDef.pulseOrder;      % Order of pulses (r = refocusing; e = editing);
MRS_opt.cohPWOrder      = seqDef.cohPWOrder;      % Coherence pathway selection order
MRS_opt.refocWaveform   = seqDef.refocWaveform;   % Name of the file containing the refocusing pulse waveform
MRS_opt.refocDuration   = seqDef.refocDuration;   % Duration of the refocusing pulse in ms
MRS_opt.refocFlipAngle  = seqDef.flipAngle;       % Flip angle of the refocusing pulse in degrees

% The following only for spectral editing experiments
if any(strcmpi(MRS_opt.seq, {'MEGA', 'HERMES', 'HERCULES'}))
    nEdit = numSubSpectra(MRS_opt.seq);             % 2 for MEGA, 4 for HERMES/HERCULES
    MRS_opt.editTarget      = seqDef.editTarget;    % Options: GABA/GSH/Lac/PE
    MRS_opt.editFreqs       = seqDef.editFreqs;     % Editing pulse frequencies (in ppm)
    editWaveform = seqDef.editWaveform;             % File name (or cell array of names) of the editing pulse waveforms
    if iscell(editWaveform) && isscalar(editWaveform)
        editWaveform = editWaveform{1};
    end
    if ~iscell(editWaveform)                        % One waveform for all sub-experiments
        editWaveform = repmat({editWaveform}, 1, nEdit);
    end
    MRS_opt.editWaveform    = editWaveform;
    MRS_opt.editDurations   = broadcastToN(seqDef.editDurations, nEdit);  % Duration(s) of the editing pulses in ms
    MRS_opt.editFlipAngle   = broadcastToN(seqDef.editFlipAngle, nEdit);  % Flip angle(s) of the editing pulses in degrees
end

if isfield(seqDef, 'addRefSinglet')
    MRS_opt.addRefSinglet  = seqDef.addRefSinglet;  % Add a reference singlet at 0 ppm?
else
    MRS_opt.addRefSinglet  = 0;                     % Default: Do not add
end
end
