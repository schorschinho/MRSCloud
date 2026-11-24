function out = finalizeSubSpectrum(out, seq, taus, centreFreq)
% FINALIZESUBSPECTRUM Fix the ppm axis and fill the FID-A header fields.
%
%   out = finalizeSubSpectrum(out, seq, taus, centreFreq) takes a spectrum
%   straight from sim_readout and
%     1. shifts the frequency axis from the simulation carrier (centreFreq,
%        ppm) to 4.65 ppm and then moves f0 to 4.68 ppm, so that the ppm
%        axis is centred as in in-vivo data;
%     2. sets the sequence name, echo time (sum of taus, ms), simulation
%        type and the other fields FID-A's processing tools expect.
%
%   See also sim_signals, readoutSubSpectra, sim_readout.

% Shift ppm axis by centreFreq
out = op_freqshift(out, (4.65-centreFreq)*out.txfrq*1e-6);
% Shift f0 from 4.65 to 4.68
out = op_movef0(out, 0.03*out.txfrq*1e-6);

% Fill in structure header fields
out.seq = seq;
out.te = sum(taus);
out.sim = 'shaped';
out.centerFreq = centreFreq;

% Additional fields for compatibility with FID-A processing tools
out.sz = size(out.specs);
out.date = date;
out.dims.t = 1;
out.dims.coils = 0;
out.dims.averages = 0;
out.dims.subSpecs = 0;
out.dims.extras = 0;
out.averages = 1;
out.rawAverages = 1;
out.subspecs = 1;
out.rawSubspecs = 1;
out.flags.writtentostruct = 1;
out.flags.gotparams = 1;
out.flags.leftshifted = 0;
out.flags.filtered = 0;
out.flags.zeropadded = 0;
out.flags.freqcorrected = 0;
out.flags.phasecorrected = 0;
out.flags.averaged = 1;
out.flags.addedrcvrs = 1;
out.flags.subtracted = 1;
out.flags.writtentotext = 0;
out.flags.downsampled = 0;
out.flags.isISIS = 0;
out.seq = char(seq);
end
