function n = numSubSpectra(seq)
% NUMSUBSPECTRA Number of sub-spectra (sub-experiments) of an acquisition.
%
%   n = numSubSpectra(seq) returns 1 for 'UnEdited', 2 for 'MEGA' and 4 for
%   'HERMES' and 'HERCULES'.
%
%   See also sim_signals.

switch seq
    case 'UnEdited'
        n = 1;
    case 'MEGA'
        n = 2;
    case {'HERMES', 'HERCULES'}
        n = 4;
    otherwise
        error('Unknown sequence type "%s" (expected UnEdited, MEGA, HERMES or HERCULES).', seq);
end
end
