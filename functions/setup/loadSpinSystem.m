function MRS_opt = loadSpinSystem(MRS_opt)
% LOADSPINSYSTEM Load the spin system of one metabolite (from FID-A).
%
%   MRS_opt = loadSpinSystem(MRS_opt) looks up the spin system named
%   MRS_opt.metab in the FID-A file spinSystems.mat, shifts all chemical
%   shifts by -MRS_opt.centreFreq (the carrier frequency, in ppm) and stores
%   the result in MRS_opt.sys.
%
%   See also setupSequences.

spinSystems = load('spinSystems');
sys = spinSystems.(['sys' MRS_opt.metab]);
for k = 1:length(sys)
    sys(k).shifts = sys(k).shifts - MRS_opt.centreFreq;
end
MRS_opt.sys = sys;
end
