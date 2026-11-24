function MRS_opt = setupSequences(MRS_opt)
% SETUPSEQUENCES Prepare everything sim_signals needs for one metabolite.
%
%   MRS_opt = setupSequences(MRS_opt) takes the flat options structure that
%   run_simulations_cloud assembled from the JSON files (plus MRS_opt.metab,
%   the metabolite to simulate) and adds the derived quantities: spin system,
%   spatial grid, RF pulses, gradients, Hamiltonian, timings and propagators.
%   The individual steps live in functions/setup/.
%
%   See also run_simulations_cloud, sim_signals.

% Constants
MRS_opt.gamma   = 42577000; % gyromagnetic ratio (1H = 42.58 MHz/T)

MRS_opt = loadSpinSystem(MRS_opt);      % MRS_opt.sys
MRS_opt = buildSpatialGrid(MRS_opt);    % MRS_opt.x/.y/.z
MRS_opt = loadRefocWaveform(MRS_opt);   % MRS_opt.refRF
MRS_opt = loadEditPulses(MRS_opt);      % MRS_opt.editRF (edited sequences)
MRS_opt = setupGradients(MRS_opt);      % MRS_opt.Gx/.Gy

% Hamiltonian matrices and starting density matrix
[MRS_opt.H, MRS_opt.d] = sim_Hamiltonian_mgs(MRS_opt.sys, MRS_opt.Bo);

MRS_opt = computeTimings(MRS_opt);      % MRS_opt.taus/.delays/.subTEs
printSimulationSummary(MRS_opt);
MRS_opt = computePropagators(MRS_opt);  % MRS_opt.Qrefoc/.Qrefoc2/.Qedit
end
