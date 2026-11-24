function dAvg = averageDensityMatrices(dCell)
% AVERAGEDENSITYMATRICES Sum the density matrices of all spatial positions.
%
%   dAvg = averageDensityMatrices(dCell) adds up the density matrices in the
%   cell array dCell (one per spatial position) with sim_dAdd. The sum is not
%   divided by the number of positions; sim_signals rescales the final
%   spectra instead.
%
%   See also sim_signals, sim_dAdd.

dAvg = struct([]);
for k = 1:numel(dCell)
    dAvg = sim_dAdd(dAvg, dCell{k});
end
end
