function out = readoutSubSpectra(d, H, Npts, sw, lw, centreFreq, seq, taus)
% READOUTSUBSPECTRA Acquire the signal of every sub-experiment.
%
%   out = readoutSubSpectra(d, H, Npts, sw, lw, centreFreq, seq, taus) reads
%   out each density matrix in the cell array d along y (90 degree phase)
%   with Npts points, spectral width sw (Hz) and exponential line
%   broadening lw (Hz), and finalizes the resulting FID-A structures (see
%   finalizeSubSpectrum). Returns a cell array of the same size as d.
%
%   See also sim_signals, finalizeSubSpectrum, sim_readout.

out = cell(size(d));
for k = 1:numel(d)
    [out{k}, ~] = sim_readout(d{k}, H, Npts, sw, lw, 90, 'L');
    out{k} = finalizeSubSpectrum(out{k}, seq, taus, centreFreq);
end
end
