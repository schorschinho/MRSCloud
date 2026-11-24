function MRS_opt = computePropagators(MRS_opt)
% COMPUTEPROPAGATORS Spin-evolution propagators of the shaped RF pulses.
%
%   MRS_opt = computePropagators(MRS_opt) calculates, for every x position of
%   the spatial grid, the propagator of the refocusing pulse
%   (MRS_opt.Qrefoc, plus the time-reversed/phase-shifted MRS_opt.Qrefoc2 for
%   STEAM) and, for edited sequences, one propagator per editing pulse
%   (MRS_opt.Qedit). Requires MRS_opt.H (Hamiltonian), .refRF, .x and the
%   gradient strengths from setupGradients. For gradient-modulated pulses the
%   gradient is baked into the waveform and MRS_opt.Gx/.Gy are reset to 0.
%
%   See also setupSequences, calc_shapedRF_propagator_refoc,
%   calc_shapedRF_propagator_edit.

seq             = MRS_opt.seq;
localization    = MRS_opt.localization;
refocDuration   = MRS_opt.refocDuration;
refocFlipAngle  = MRS_opt.refocFlipAngle;
H               = MRS_opt.H;
refRF           = MRS_opt.refRF;
if find(strcmpi(MRS_opt.seq, ["MEGA", "HERMES", "HERCULES"]))
    editDurations   = MRS_opt.editDurations;
    editFlipAngle   = MRS_opt.editFlipAngle;
end

% Create the propagators for the refocusing pulse ONLY in the X direction with an assumption x=y, i.e., the voxel is isotropic
% Check if this is a gradient modulated pulse.  If so, scale the GM functions
% according to Gx and Gy, and then set Gx and Gy both equal to zero:
if refRF.isGM
    refRFX=rf_scaleGrad(refRF,MRS_opt.Gx);
    refRFY=rf_scaleGrad(refRF,MRS_opt.Gy);
    MRS_opt.Gx=0;
    MRS_opt.Gy=0;
else
    refRFX=refRF;
    refRFY=refRF;
end

for X=1:length(MRS_opt.x)  %Use this if you do have the MATLAB parallel processing toolbox
    % Input arguments: (H,RF,Tp,flipAngle,phase,dfdx,grad)
    switch localization
        case 'STEAM'
            refRFXreversed  = rf_timeReverse(refRFX);
            [Qrefoc{X}]  = calc_shapedRF_propagator_refoc(H, refRFX, refocDuration, refocFlipAngle, 0, MRS_opt.x(X), MRS_opt.Gx);
            [Qrefoc2{X}]  = calc_shapedRF_propagator_refoc(H, refRFXreversed, refocDuration, refocFlipAngle, 180, MRS_opt.x(X), MRS_opt.Gx);
        otherwise
            [Qrefoc{X}]  = calc_shapedRF_propagator_refoc(H, refRFX, refocDuration, refocFlipAngle, 0, MRS_opt.x(X), MRS_opt.Gx);
    end
end
MRS_opt.Qrefoc = Qrefoc;
if exist('Qrefoc2')
    MRS_opt.Qrefoc2 = Qrefoc2;
end


% Create the propagators for the editing pulses
if find(strcmpi(seq, {'MEGA', 'HERMES', 'HERCULES'}))
    
    MRS_opt.Qedit{1}    = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRF{1},editDurations(1),editFlipAngle(1),0);
    MRS_opt.Qedit{2}    = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRF{2},editDurations(2),editFlipAngle(2),0);
    
    if strcmp(MRS_opt.seq, 'HERCULES') || strcmp(MRS_opt.seq, 'HERMES')
        
        MRS_opt.Qedit{3}    = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRF{3},editDurations(3),editFlipAngle(3),0);
        MRS_opt.Qedit{4}    = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRF{4},editDurations(4),editFlipAngle(4),0);
        
    end
    
end
end
