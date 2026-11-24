function added = addMeasuredMM(mmDef, MRS_opt, save_dir)
% ADDMEASUREDMM Add a measured macromolecule basis function to the simulations.
%
%   added = addMeasuredMM(mmDef, MRS_opt, save_dir) checks whether the
%   measured macromolecule (MM) spectrum described by mmDef (a structure read
%   from mm_library/*.json) is compatible with the simulated sequence: field
%   strength and echo time must agree within 3 % (otherwise it is rejected),
%   and mismatches in vendor, localization and implementation produce
%   warnings. If it is compatible, the MM spectrum is read, scaled to the
%   NAA singlet of the simulation, shifted to the same ppm axis and saved as
%   <...>MMmeas.mat next to the simulated metabolite files in save_dir (which
%   must already contain the NAA simulation). Returns true if it was added.
%
%   The measured spectrum must have the same number of points and spectral
%   width as the simulations; it is not resampled.
%
%   See also run_simulations_cloud, fit_makeBasis, io_readlcmraw.

% Start with the default, only to be set to 0 if one of the ifs below
% hits an exclusion criterion
compatible = 1;
numbersToCompare = {'Bo','TE'};
for cc = 1:length(numbersToCompare)
    diffValues = abs(mmDef.(numbersToCompare{cc}) - MRS_opt.(numbersToCompare{cc}));
    maxValue = max(mmDef.(numbersToCompare{cc}), MRS_opt.(numbersToCompare{cc}));
    if diffValues/maxValue > 0.03
        fprintf('CRITICAL: %s differs by more than 3%% between simulations (%1.2f) and measured MM (%1.2f). Choose a better-suited MM! \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
        compatible = 0;
    elseif diffValues/maxValue > 0.001
        fprintf('WARNING: %s differs by more than 0.1%% but less than 3%% between simulations (%1.2f) and measured MM (%1.2f). \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
    else
        fprintf('SUCCESS: %s differs by less than 0.1%% between simulations (%1.2f) and measured MM (%1.2f). \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
    end
end

stringsToCompare = {'vendor', 'localization', 'implementation'};
for dd = 1:length(stringsToCompare)
    if strcmpi(mmDef.(stringsToCompare{dd}), MRS_opt.(stringsToCompare{dd})) ~= 1
        fprintf('WARNING: Different %s between simulations (%s) and measured MM (%s). \n', stringsToCompare{dd}, mmDef.(stringsToCompare{dd}), MRS_opt.(stringsToCompare{dd}));
    else
        fprintf('SUCCESS: Simulations (%s) and measured MM (%s) have the same %s. \n', mmDef.(stringsToCompare{dd}), MRS_opt.(stringsToCompare{dd}), stringsToCompare{dd});
    end
end

if ~compatible
    fprintf('No measured MM basis function added because of a critical parameter mismatch. \n');
    added = false;
    return
end

MM = io_readlcmraw(mmDef.mmFileName, 'raw');

% Scale MM relative to the NAA singlet
whichNAASim = dir([save_dir filesep '*NAA.mat']);
outA        = load(fullfile(whichNAASim.folder, whichNAASim.name), 'outA');
NAA         = outA.outA;
maxNAA      = max(real(NAA.specs));
maxMM       = max(real(MM.specs));
MM          = op_ampScale(MM, 1/(maxMM/maxNAA));
% Remove DC offset
MM          = op_dccorr_FID_A(MM,'p');

% Bring MM and NAA to the same chemical shift axis
% This will only work if the spectral width is the same between
% simulations and MM acquisitions (if not, we'll need to resample!)
% Determine the shift between the two ppm axes first:
ppmShift    = max(MM.ppm) - max(NAA.ppm);
% Shift the MM ppm axis to the metabolite ppm axis
MM.ppm      = MM.ppm - ppmShift;
% Now, we also need to shift the MM spectrum itself by the same
% amount:
% Get the time axis
t           = repmat(MM.t',[1 MM.sz(2:end,1)]);
% Field strength
hzpppm      = MM.Bo*42.577;
% Calculate the required frequency shift from the ppm axis shift
f           = (ppmShift)*hzpppm;
% Shift the time-domain data by that amount
fids        = MM.fids;
fids        = fids.*exp(1j*f*2*pi.*t);
% Transform back and save
specs       = fftshift(ifft(fids,[],MM.dims.t));
MM.fids     = fids;
MM.specs    = specs;

% Fill a few fields and save next to the simulations
MM.name = 'MMmeas';
MM.linewidth = NAA.linewidth;
MMoutputFile = strrep(whichNAASim.name, 'NAA', 'MMmeas');
saveMMTo = fullfile(whichNAASim.folder, MMoutputFile);
save(saveMMTo, 'MM');

fprintf('Measured basis function added. \n');
added = true;
end
