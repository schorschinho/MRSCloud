function MRS_opt = setupGradients(MRS_opt)
% SETUPGRADIENTS Slice-selection gradient strengths for the refocusing pulse.
%
%   MRS_opt = setupGradients(MRS_opt) sets MRS_opt.Gx and MRS_opt.Gy.
%   For ordinary pulses these are gradient strengths in G/cm that select the
%   nominal voxel thickness (thkX/thkY, cm); for gradient-modulated pulses
%   they are unitless scaling factors of the gradient waveform.
%
%   See also setupSequences.

gamma           = MRS_opt.gamma;
refocDuration   = MRS_opt.refocDuration;
refRF           = MRS_opt.refRF;

if ~refRF.isGM
    % Non-gradient modulated pulse - Calculating the x and y gradient 
    % strengths for the desired slice thickness
    MRS_opt.Gx=(refRF.tbw/(refocDuration/1000))/(gamma*MRS_opt.thkX/10000); %[G/cm]
    MRS_opt.Gy=(refRF.tbw/(refocDuration/1000))/(gamma*MRS_opt.thkY/10000); %[G/cm]
else
    %Gradient modulated pulse
    %1.  Calculating the unitless scaling factor for the GM waveform.
    MRS_opt.Gx=(refRF.tthk/(refocDuration/1000))/MRS_opt.thkX;
    MRS_opt.Gy=(refRF.tthk/(refocDuration/1000))/MRS_opt.thkY;
end
end
