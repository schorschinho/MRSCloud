% apply_propagator_edit.m
%
% USAGE:
% d_out = apply_propagator_edit(d_in,H,Q1)
%
% DESCRIPTION:
% Applies the precomputed propagator Q1 of a shaped editing pulse (from
% calc_shapedRF_propagator_edit) to the density matrix d_in. This is a thin
% wrapper around apply_propagator, kept so that the name documents which pulse
% is applied; see there for the inputs and outputs.

function d_out = apply_propagator_edit(d_in,H,Q1)

d_out = apply_propagator(d_in,H,Q1);
end
