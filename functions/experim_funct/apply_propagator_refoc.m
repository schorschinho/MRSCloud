% apply_propagator_refoc.m
% Based on sim_evolve.m by Jamie Near, 2014.
%
% USAGE:
% d_out = apply_propagator_refoc(d_in,H,Q1)
%
% DESCRIPTION:
% Applies a precomputed propagator of a shaped refocusing pulse to a density
% matrix: d_out = Q' * d_in * Q for every part of the spin system. The
% propagators are calculated once per spatial position by
% calc_shapedRF_propagator_refoc, which is much cheaper than recomputing the
% pulse for every metabolite and sub-experiment. (The three apply_propagator_*
% functions are identical; the names only document which pulse is applied.)
%
% INPUTS:
% d_in      = input density matrix structure (cell array, one entry per part
%             of the spin system).
% H         = Hamiltonian operator structure (only its length is used).
% Q1        = propagator of the pulse (cell array, as returned by
%             calc_shapedRF_propagator_refoc).
%
% OUTPUTS:
% d_out     = output density matrix following the pulse.

function d_out = apply_propagator_refoc(d_in,H,Q1)

for n=1:length(H) %JN - loop through the different parts of the spin-system
    %     p=expm(1i*H(n).HAB*t);
        d_out{n} = Q1{n}' * d_in{n} * Q1{n};    
end
end



