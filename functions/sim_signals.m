function [MRS_opt,outA,outB,outC,outD] = sim_signals(MRS_opt)
% SIM_SIGNALS Simulate the signal of one metabolite and save it to disk.
%
%   [MRS_opt,outA,outB,outC,outD] = sim_signals(MRS_opt) runs the pulse
%   sequence described by MRS_opt (as prepared by setupSequences) for the
%   metabolite MRS_opt.metab, averages over the spatial grid, and writes a
%   FID-A structure per sub-spectrum to
%   <save_dir>/<vendor>_<seq>_<localization>_<implementation>_TE<TE>_<metab>.mat
%
%   Sub-spectra: UnEdited -> outA; MEGA -> outA, outB (edit-on/edit-off);
%   HERMES and HERCULES -> outA..outD. Unrequested outputs are not assigned.
%
%   Sequence flow (every sequence is a chain of phases separated by free
%   evolution and coherence pathway filters, cohPWOrder, indexed by cohPWIdx):
%     1. ideal excitation, filter, delay 1
%     2. first refocusing pulse (PRESS/STEAM: one pulse; sLASER: a pair),
%        summed over the x positions
%     3. first editing pulse (edited sequences only), which splits the
%        density matrix into one per sub-experiment
%     4. second refocusing pulse(s), summed over the y positions
%     5. second editing pulse (edited) or final filter/delay (unedited), and
%        readout
%   Sub-experiments are carried around as cell arrays d{1..nSub}, nSub being
%   1 (UnEdited), 2 (MEGA) or 4 (HERMES/HERCULES).
%
%   Edited sLASER (MEGA/HERMES/HERCULES) exists in two implementations that
%   differ in pulse order: JHU (refoc-edit-refoc-refoc-refoc-edit) and CMRR
%   (edit-refoc-refoc-refoc-edit-refoc). Earlier versions of the JHU branch
%   crashed with an unassigned output because the output after the final
%   editing pulse was never set; it is now taken without a further filter.
%
%   See also setupSequences, run_simulations_cloud, numSubSpectra,
%   readoutSubSpectra.

% Set up some variables we'll need
TE             = MRS_opt.TE;    % Echo time [ms]
vendor         = MRS_opt.vendor;
seq            = MRS_opt.seq;
localization   = MRS_opt.localization;
implementation = MRS_opt.implementation;
metab          = MRS_opt.metab;

% sim_ arguments
d              = MRS_opt.d;             % Density matrix
H              = MRS_opt.H;             % Hamiltonian
delays         = MRS_opt.delays;
cohPWOrder     = MRS_opt.cohPWOrder;    % Coherence pathway order
Qrefoc         = MRS_opt.Qrefoc;        % Propagator for the refocusing pulse
if isfield (MRS_opt, 'Qrefoc2')
    Qrefoc2        = MRS_opt.Qrefoc2;       % Alternative propagator for the refocusing pulse (for reversed 90 in STEAM)
end
if isfield (MRS_opt, 'Qedit')
    Qedit          = MRS_opt.Qedit;     % Propagator for the editing pulse
end
x_pos          = MRS_opt.x;
nX             = MRS_opt.nX;
nY             = MRS_opt.nY;
fovX           = MRS_opt.fovX;
fovY           = MRS_opt.fovY;
thkX           = MRS_opt.thkX;
thkY           = MRS_opt.thkY;
y_pos          = MRS_opt.y;
Npts           = MRS_opt.Npts;
sw             = MRS_opt.sw;
lw             = MRS_opt.lw;
taus           = MRS_opt.taus;
centreFreq     = MRS_opt.centreFreq;

nSub           = numSubSpectra(seq);    % Number of sub-spectra
isEdited       = nSub > 1;

% Prepare output, set up log statement
fprintf('Simulating %s ... \n', metab);
out_name       = [vendor '_' seq '_' localization '_' implementation '_TE' num2str(TE) '_' metab '.mat'];
save_dir       = MRS_opt.save_dir; % scnh
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end


%% Start the sequence
% 1. IDEAL EXCITATION (all sequences start with this)
d = sim_excite(d, H, 'x');
logStep(metab, 'Ideal excitation along x direction.');
% Then we apply the coherence pathway filter for the first time
cohPWIdx = 1;
d = sim_apply_pfilter(d, H, cohPWOrder(cohPWIdx));
logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;
% Then we let the first delay pass until the first refocusing pulse
% starts
d = sim_evolve(d, H, delays(1)/1000);
logStep(metab, 'Free evolution for %2.5d ms.', delays(1));

% 2. FIRST REFOCUSING
switch localization

    case {'PRESS', 'STEAM'}

        switch localization
            case 'PRESS'
                whichQRefoc = Qrefoc;
            case 'STEAM'
                % Reversed for STEAM (need to make this more flexible)
                whichQRefoc = Qrefoc2;
        end

        % For PRESS/STEAM, we apply the refocusing propagator once:
        logStep(metab, 'Applying refocusing pulse.');
        dX = cell(1, length(x_pos));
        parfor X=1:length(x_pos)
            dX{X} = apply_propagator_refoc(d, H, whichQRefoc{X});  %Refocusing in the X-direction
        end
        d_A = averageDensityMatrices(dX);
        % Filter the desired pathway (+1 after the 180 for PRESS; 0 after the 90 for STEAM)
        d_A = sim_apply_pfilter(d_A, H, cohPWOrder(cohPWIdx));
        logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
        cohPWIdx = cohPWIdx + 1;

    case 'sLASER'
        % For sLASER, we have a pair of refocusing pulses. Note that the
        % second refocusing pulse in this pair is preceded by the editing
        % pulse, so if this is an editing sequence, the entire
        % ref-edit-ref block is built in the next section instead.
        if ~isEdited
            filt1 = cohPWOrder(cohPWIdx);
            filt2 = cohPWOrder(cohPWIdx + 1);
            cohPWIdx = cohPWIdx + 2;
            logStep(metab, 'Applying refocusing pulse pair (filters %+d, %+d).', filt1, filt2);
            dX = cell(1, length(x_pos));
            parfor X=1:length(x_pos)
                dX{X} = refocusingPair(d, H, Qrefoc{X}, filt1, filt2, delays(2), delays(3));
            end
            d_A = averageDensityMatrices(dX);
        end
end


% 3. FIRST EDITING
% Obviously only important for edited sequences
if ~isEdited
    if any(strcmp(localization, {'PRESS', 'STEAM'}))
        % Nothing happening here. Let the second delay pass (between the
        % two refocusing pulses for PRESS; the mixing time TM between the
        % second and third 90-degree pulses for STEAM).
        d_A = sim_evolve(d_A, H, delays(2)/1000);
        logStep(metab, 'Free evolution for %2.5d ms.', delays(2));
    end
else
    switch localization
        case 'PRESS'
            [cohPWIdx, dSub] = simMegaPressEdit1(d_A, H, delays, Qedit, metab, cohPWOrder, cohPWIdx, nSub);
        case 'sLASER'
            [cohPWIdx, dSub] = simMegaSlaserEdit1(d, H, delays, Qrefoc, Qedit, metab, x_pos, cohPWOrder, cohPWIdx, implementation, nSub);
    end
end


% 4. SECOND REFOCUSING
% Loop over the y positions; each entry holds a cell array of sub-experiments
dY = cell(1, length(y_pos));
if ~isEdited
    switch localization
        case {'PRESS', 'STEAM'}
            logStep(metab, 'Applying refocusing pulse.');
            parfor Y=1:length(y_pos)
                dY{Y} = {apply_propagator_refoc(d_A, H, Qrefoc{Y})};
            end

        case 'sLASER'
            % For sLASER, we have a pair of refocusing pulses
            filt3 = cohPWOrder(cohPWIdx);
            filt4 = cohPWOrder(cohPWIdx + 1);
            cohPWIdx = cohPWIdx + 2;
            logStep(metab, 'Applying refocusing pulse pair (filters %+d, %+d).', filt3, filt4);
            parfor Y=1:length(y_pos)
                dY{Y} = {refocusingPair(d_A, H, Qrefoc{Y}, filt3, filt4, delays(4), delays(5))};
            end
    end
else
    switch localization
        case 'PRESS'
            parfor Y=1:length(y_pos)
                dY{Y} = refocusAll(dSub, H, Qrefoc{Y});
            end
        case 'sLASER'
            parfor Y=1:length(y_pos)
                dY{Y} = simMegaSlaserRef2(H, Qrefoc{Y}, Qedit, delays, cohPWOrder, cohPWIdx, implementation, dSub);
            end
    end
end

% Now combine the outputs over the y positions (done outside the parfor
% loop because the sum is order-dependent):
dSum = cell(1, nSub);
for k = 1:nSub
    dSum{k} = struct([]);
    for Y = 1:length(y_pos)
        dSum{k} = sim_dAdd(dSum{k}, dY{Y}{k});
    end
end


% 5. SECOND EDITING (edited) / FINAL FILTER AND DELAY (unedited), READOUT
if ~isEdited
    if any(strcmp(localization, {'PRESS', 'STEAM'}))
        % Apply final p filter
        dSum{1} = sim_apply_pfilter(dSum{1}, H, cohPWOrder(cohPWIdx));
        logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
        cohPWIdx = cohPWIdx + 1;

        % Let third (PRESS) delay pass
        dSum{1} = sim_evolve(dSum{1}, H, delays(3)/1000);
        logStep(metab, 'Free evolution for %2.5d ms.', delays(3));
    end

    % Read out the signal
    out = cell(1, 1);
    out{1} = sim_readout(dSum{1}, H, Npts, sw, lw, 90, 'L'); %Readout along y (90 degree phase);
    logStep(metab, 'Readout.');

    % Shift ppm axis by centreFreq, so that it is centered on 4.68 ppm
    out{1} = op_freqshift(out{1}, (4.65-centreFreq)*out{1}.txfrq*1e-6);
    % Shift f0 from 4.65 to 4.68
    out{1} = op_movef0(out{1}, 0.03*out{1}.txfrq*1e-6);
else
    switch localization
        case 'PRESS'
            [~, out] = simMegaPressReadout(H, delays, Qedit, Npts, sw, lw, centreFreq, seq, taus, metab, cohPWOrder, cohPWIdx, dSum);
        case 'sLASER'
            out = simMegaSlaserReadout(H, delays, Npts, sw, lw, centreFreq, seq, taus, metab, dSum);
    end
end

fprintf('done!\n');


%% Scale, clean up and save the results
% For consistent scaling across different shaped simulations, we need to:
% 1.  Scale down by the total number of simulations run (since these were
%     all added together).
numSims = (nX*nY);

% 2.  Scale by the total size of the simulated region, relative to the size
%     of the voxel.
if fovX>thkX
    voxRatio = (thkX*thkY)/(fovX*fovY);
else
    voxRatio = 1;
end

for k = 1:nSub
    out{k} = op_ampScale(out{k}, 1/numSims);
    out{k} = op_ampScale(out{k}, 1/voxRatio);
    % Correct residual DC offset
    out{k} = op_dccorr_FID_A(out{k}, 'p');
    % Write metabolite name tags into the output
    out{k}.name = metab;
    if isEdited
        out{k}.centerFreq = centreFreq;
    end
end
if ~isEdited
    out{1}.centerFreq = centreFreq;
end

% Save as variables outA..outD
toSave = struct();
for k = 1:nSub
    toSave.(['out' char('A' + k - 1)]) = out{k};
end
save(fullfile(save_dir, out_name), '-struct', 'toSave');

% Hand back the requested sub-spectra
outA = out{1};
if nSub >= 2
    outB = out{2};
end
if nSub == 4
    outC = out{3};
    outD = out{4};
end

end


%% Phase helpers: apply one operation to every sub-experiment (cell array)
function d = evolveAll(d, H, t_ms)
% Free evolution for t_ms milliseconds.
d = cellfun(@(x) sim_evolve(x, H, t_ms/1000), d, 'UniformOutput', false);
end

function d = filterAll(d, H, p)
% Coherence pathway filter for pathway p.
d = cellfun(@(x) sim_apply_pfilter(x, H, p), d, 'UniformOutput', false);
end

function d = refocusAll(d, H, Q)
% Refocusing pulse (propagator Q).
d = cellfun(@(x) apply_propagator_refoc(x, H, Q), d, 'UniformOutput', false);
end

function d = editAll(d, H, Qedit)
% Editing pulse: sub-experiment k uses editing propagator Qedit{k}.
for k = 1:numel(d)
    d{k} = apply_propagator_edit(d{k}, H, Qedit{k});
end
end

function d = splitEdit(d_A, H, Qedit, nSub)
% Split one density matrix into nSub sub-experiments by applying the
% editing pulses Qedit{1..nSub}.
d = cell(1, nSub);
for k = 1:nSub
    d{k} = apply_propagator_edit(d_A, H, Qedit{k});
end
end

function d_out = refocusingPair(d, H, Q, filtA, filtB, delayA, delayB)
% sLASER pair of refocusing pulses (unedited): 180 - filter - delay - 180 -
% filter - delay.
d_out = apply_propagator_refoc(d, H, Q);
d_out = sim_apply_pfilter(d_out, H, filtA);
d_out = sim_evolve(d_out, H, delayA/1000);
d_out = apply_propagator_refoc(d_out, H, Q);
d_out = sim_apply_pfilter(d_out, H, filtB);
d_out = sim_evolve(d_out, H, delayB/1000);
end

function logStep(metab, fmt, varargin)
% Progress message prefixed with the metabolite name.
fprintf(['Simulating %s: ' fmt ' \n'], metab, varargin{:});
end


%% MEGA-PRESS / HERMES / HERCULES-PRESS phases
function [cohPWIdx, d] = simMegaPressEdit1(d_A, H, delays, Qedit, metab, cohPWOrder, cohPWIdx, nSub)
% Phase 3: second delay, first editing pulse (splits into nSub
% sub-experiments), filter, third delay.

% First, evolve by the second delay
d_A = sim_evolve(d_A, H, delays(2)/1000);
logStep(metab, 'Free evolution for %2.5d ms.', delays(2));

% Now, we're splitting up the density matrix: one for each editing
% sub-experiment:
d = splitEdit(d_A, H, Qedit, nSub);
logStep(metab, 'Applying editing pulse.');

% Apply the coherence pathway filter
d = filterAll(d, H, cohPWOrder(cohPWIdx));
logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Evolve by delays(3)
d = evolveAll(d, H, delays(3));
logStep(metab, 'Free evolution for %2.5d ms.', delays(3));
end

function [cohPWIdx, out] = simMegaPressReadout(H, delays, Qedit, Npts, sw, lw, centreFreq, seq, taus, metab, cohPWOrder, cohPWIdx, d)
% Phase 5: filter, fourth delay, second editing pulse, filter, last delay,
% readout.

% Apply the coherence pathway filter
d = filterAll(d, H, cohPWOrder(cohPWIdx));
logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Let the fourth delay pass (between second refocusing and second editing pulse)
d = evolveAll(d, H, delays(4));
logStep(metab, 'Free evolution for %2.5d ms.', delays(4));

% Apply second editing pulse
d = editAll(d, H, Qedit);
logStep(metab, 'Applying editing pulse.');

% Apply the coherence pathway filter
d = filterAll(d, H, cohPWOrder(cohPWIdx));
logStep(metab, 'Applying coherence pathway filter (%+d).', cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Let the last delay pass (between second editing pulse and readout)
d = evolveAll(d, H, delays(5));

% Readout
out = readoutSubSpectra(d, H, Npts, sw, lw, centreFreq, seq, taus);
logStep(metab, 'Readout.');
end


%% MEGA-sLASER / HERMES / HERCULES-sLASER phases
% The two implementations differ in the order of the pulses (pulseOrder in
% the sequence definition):
%   JHU : refoc - edit - refoc - refoc - refoc - edit   - readout
%   CMRR: edit - refoc - refoc - refoc - edit - refoc   - readout
% Editing pulses do not change the coherence order; refocusing pulses do.
function [cohPWIdx, d] = simMegaSlaserEdit1(d_A, H, delays, Qrefoc, Qedit, metab, x_pos, cohPWOrder, cohPWIdx, implementation, nSub)
% Phase 3: the first three pulses (JHU: refoc-edit-refoc; CMRR:
% edit-refoc-refoc), summed over the x positions; then the fourth delay.
% The (first) editing pulse splits the density matrix into sub-experiments.
filt1 = cohPWOrder(cohPWIdx);
filt2 = cohPWOrder(cohPWIdx + 1);
filt3 = cohPWOrder(cohPWIdx + 2);
cohPWIdx = cohPWIdx + 3;
isCMRR = strcmp(implementation, 'CMRR');

dX = cell(1, length(x_pos));
parfor X=1:length(x_pos)
    if isCMRR
        % Editing pulse first; splits the density matrix into sub-experiments
        dT = splitEdit(d_A, H, Qedit, nSub);
        dT = evolveAll(dT, H, delays(2));
        % First 180
        dT = refocusAll(dT, H, Qrefoc{X});
        dT = filterAll(dT, H, filt2);
        dT = evolveAll(dT, H, delays(3));
    else
        % JHU: first 180 first, then edit (the edit splits into sub-experiments)
        dRef = apply_propagator_refoc(d_A, H, Qrefoc{X});
        dRef = sim_apply_pfilter(dRef, H, filt1);
        dRef = sim_evolve(dRef, H, delays(2)/1000);
        dT = splitEdit(dRef, H, Qedit, nSub);
        dT = filterAll(dT, H, filt2);
        dT = evolveAll(dT, H, delays(3));
    end
    % Second 180
    dT = refocusAll(dT, H, Qrefoc{X});
    dX{X} = filterAll(dT, H, filt3);
end
logStep(metab, 'Applied first three pulses (%s order).', implementation);

% Calculate average density matrix over the x positions
d = cell(1, nSub);
for k = 1:nSub
    d{k} = struct([]);
    for X = 1:length(x_pos)
        d{k} = sim_dAdd(d{k}, dX{X}{k});
    end
end

% Let fourth delay pass (second 180 to next first 180)
d = evolveAll(d, H, delays(4));
logStep(metab, 'Free evolution for %2.5d ms.', delays(4));
end

function d_out = simMegaSlaserRef2(H, Qrefoc, Qedit, delays, cohPWOrder, cohPWIdx, implementation, d)
% Phase 4: the last three pulses (JHU: refoc-refoc-edit; CMRR:
% refoc-edit-refoc) for one y position. There is no coherence pathway filter
% after the final editing pulse of the JHU sequence (readout follows).
filt1 = cohPWOrder(cohPWIdx);
filt2 = cohPWOrder(cohPWIdx + 1);
filt3 = cohPWOrder(cohPWIdx + 2);

% First of the paired refocusing pulses
d_out = refocusAll(d, H, Qrefoc);
d_out = filterAll(d_out, H, filt1);
d_out = evolveAll(d_out, H, delays(5));

if strcmp(implementation, 'CMRR')
    % Editing pulse now
    d_out = editAll(d_out, H, Qedit);
    d_out = evolveAll(d_out, H, delays(6));

    % Second of the paired refocusing pulses
    d_out = refocusAll(d_out, H, Qrefoc);
    d_out = filterAll(d_out, H, filt3);
else
    % JHU: second of the refocusing pulses, then the editing pulse
    d_out = refocusAll(d_out, H, Qrefoc);
    d_out = filterAll(d_out, H, filt2);
    d_out = evolveAll(d_out, H, delays(6));
    d_out = editAll(d_out, H, Qedit);
end
end

function out = simMegaSlaserReadout(H, delays, Npts, sw, lw, centreFreq, seq, taus, metab, d)
% Phase 5: last delay, readout.
logStep(metab, 'Free evolution for %2.5d ms.', delays(7));
d = evolveAll(d, H, delays(7));

% Readout
out = readoutSubSpectra(d, H, Npts, sw, lw, centreFreq, seq, taus);
logStep(metab, 'Readout.');
end
