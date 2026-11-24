% apply_propagator_refoc.m
%
% USAGE:
% d_out = apply_propagator_refoc(d_in,H,Q1)
%
% DESCRIPTION:
% Applies the precomputed propagator Q1 of a shaped refocusing pulse (from
% calc_shapedRF_propagator_refoc) to the density matrix d_in. This is a thin
% wrapper around apply_propagator, kept so that the name documents which pulse
% is applied; see there for the inputs and outputs.

function d_out = apply_propagator_refoc(d_in,H,Q1)

d_out = apply_propagator(d_in,H,Q1);
end
