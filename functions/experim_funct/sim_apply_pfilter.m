% sim_apply_pfilter.m
%
% USAGE:
% d_out = sim_apply_pfilter(d_in,H,p)
%
% DESCRIPTION:
% Coherence pathway filter: keeps only the coherence order p of the density
% matrix and sets all other elements to zero (H(n).P_matrix holds the
% coherence order of every matrix element).
%
% INPUTS:
% d_in      = input density matrix structure (cell array, one entry per part
%             of the spin system).
% H         = Hamiltonian operator structure (provides P_matrix).
% p         = coherence order to keep (for example -1, 0 or +1).
%
% OUTPUTS:
% d_out     = density matrix containing only coherence order p.

function d_out = sim_apply_pfilter(d_in,H,p)
for n=1:length(H)
    d_out{n} = d_in{n} .* (H(n).P_matrix==p);
end

end