function printSimulationSummary(MRS_opt)
% PRINTSIMULATIONSUMMARY Print the sequence and simulation parameters.
%
%   printSimulationSummary(MRS_opt) writes the header block that precedes
%   every metabolite simulation to the command window. For MEGA, HERMES and
%   HERCULES this includes waveform, frequency (ppm), duration (ms) and flip
%   angle (degrees) of each editing pulse. editWaveform is a cell array of
%   file names; editFreqs, editDurations and editFlipAngle are numeric
%   vectors with one entry per editing pulse.
%
%   See also setupSequences.

vendor          = MRS_opt.vendor;
seq             = MRS_opt.seq;
localization    = MRS_opt.localization;
implementation  = MRS_opt.implementation;
TE              = MRS_opt.TE;
refocWaveform   = MRS_opt.refocWaveform;
refocDuration   = MRS_opt.refocDuration;
refocFlipAngle  = MRS_opt.refocFlipAngle;
taus            = MRS_opt.taus;

fprintf('########## MRSCloud Simulation ##########\n');
fprintf('### Sequence parameters ###\n');
fprintf('Vendor: %s\n', vendor);
fprintf('Sequence: %s\n', seq);
fprintf('Localization: %s\n', localization);
fprintf('Implementation: %s\n', implementation);
fprintf('Echo time: %2.2f ms\n', TE);
fmt = ['taus (timings between phase centers of pulses in ms): [', repmat('%2.2f, ', 1, numel(taus)-1), '%2.2f]\n'];
fprintf(fmt, taus);
fprintf('Refocusing pulse waveform: %s\n', refocWaveform);
fprintf('Refocusing pulse duration: %2.2f ms\n', refocDuration);
fprintf('Refocusing pulse flip angle: %2.2f degrees\n', refocFlipAngle);
fprintf('Refocusing gradient strength: %2.2f G/cm\n', MRS_opt.Gx);
if any(strcmpi(seq, {'MEGA', 'HERMES', 'HERCULES'}))
    for rr = 1:length(MRS_opt.editRF)
        fprintf('Editing pulse %d waveform: %s\n', rr, MRS_opt.editWaveform{rr});
        fprintf('Editing pulse %d frequency: %2.2f ppm\n', rr, MRS_opt.editFreqs(rr));
        fprintf('Editing pulse %d duration: %2.2f ms\n', rr, MRS_opt.editDurations(rr));
        fprintf('Editing pulse %d flip angle: %2.2f degrees\n', rr, MRS_opt.editFlipAngle(rr));
    end
end
fprintf('### Simulation parameters ###\n');
fprintf('Number of spatial points in x direction: %2.2f\n', MRS_opt.nX);
fprintf('Number of spatial points in y direction: %2.2f\n', MRS_opt.nY);
fprintf('Voxel size in x direction (cm): %2.2f\n', MRS_opt.thkX);
fprintf('Voxel size in y direction (cm): %2.2f\n', MRS_opt.thkY);
fprintf('Field of view in x direction (cm): %2.2f\n', MRS_opt.fovX);
fprintf('Field of view in y direction (cm): %2.2f\n', MRS_opt.fovY);
fprintf('Number of time-domain samples: %d\n', MRS_opt.Npts);
fprintf('Spectral width (Hz): %d\n', MRS_opt.sw);
end
