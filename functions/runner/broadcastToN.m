function out = broadcastToN(x, n)
% BROADCASTTON Repeat a single numeric value n times.
%
%   out = broadcastToN(x, n) turns a numeric scalar into a 1-by-n row vector.
%   This lets sequence definitions give one editing pulse duration or flip
%   angle for all sub-experiments, or one per sub-experiment. Inputs with
%   more than one element are returned unchanged.
%
%   See also parseSequenceDefinition.

if isscalar(x)
    out = repmat(x, 1, n);
else
    out = x;
end
end
