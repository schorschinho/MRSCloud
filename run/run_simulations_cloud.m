function basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON, mmJSON)
% RUN_SIMULATIONS_CLOUD Simulate a metabolite basis set and write it to disk.
%
%   basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON)
%   simulates the metabolites listed in metabSetJSON (plus Cr, CrCH2, H2O and
%   NAA, which are always included) for the sequence defined in seqDefJSON
%   with the simulation settings of simOptsJSON, and writes into save_dir:
%     - one .mat file per metabolite (see sim_signals),
%     - LCModel .BASIS files and plots (see exportBasis),
%     - an Osprey basis set BASIS_*.mat (with macromolecule and lipid basis
%       functions), and
%     - a zip archive of the folder (simOptsJSON field outputFile).
%   The Osprey basis structure is returned in basis.
%
%   basis = run_simulations_cloud(..., mmJSON) also adds a measured
%   macromolecule basis function described by mmJSON (see addMeasuredMM).
%
%   Inputs are file paths (char or string): sequence definitions are in
%   seqdef/, simulation options in simoptions/, metabolite sets in
%   simoptions/metabsets/ and macromolecule definitions in mm_library/.
%
%   WARNING: all files in save_dir are deleted before the simulation starts.
%
%   See also setupSequences, sim_signals, fit_makeBasis, exportBasis,
%   addMeasuredMM.

% Start timer
tic;

% Check the inputs (accept char and string)
if nargin < 5
    mmJSON = '';
end
save_dir     = char(save_dir);
seqDefJSON   = char(seqDefJSON);
simOptsJSON  = char(simOptsJSON);
metabSetJSON = char(metabSetJSON);
mmJSON       = char(mmJSON);
inputFiles = {seqDefJSON, simOptsJSON, metabSetJSON};
if ~isempty(mmJSON)
    inputFiles{end+1} = mmJSON;
end
for kk = 1:numel(inputFiles)
    if ~isfile(inputFiles{kk})
        error('run_simulations_cloud:fileNotFound', 'Input file not found: %s', inputFiles{kk});
    end
end

% Parse the input JSON files
seqDef   = loadjson(seqDefJSON);
simOpts  = loadjson(simOptsJSON);
metabSet = loadjson(metabSetJSON);
if ~isempty(mmJSON)
    mmDef = loadjson(mmJSON);
end

% 1. Set up the options structure from the sequence definition and the
% simulation options
MRS_opt          = parseSequenceDefinition(seqDef);
MRS_opt          = parseSimOptions(MRS_opt, simOpts);
MRS_opt.save_dir = save_dir;

% 2. Prepare the output folder (this removes everything in it)
if ~exist(save_dir, 'dir')
    mkdir(save_dir);
end
existingFiles = dir(fullfile(save_dir, '*.*'));
existingFiles = existingFiles(~[existingFiles.isdir]);
if ~isempty(existingFiles)
    warning('run_simulations_cloud:clearingOutputFolder', ...
        'Deleting %d existing file(s) in %s.', numel(existingFiles), save_dir);
end
delete([save_dir, '/*.*']);

% 3. Add some default metabolites
defaultMetabs   = {'Cr', 'CrCH2', 'H2O', 'NAA'};
metablist       = unique(horzcat(defaultMetabs, metabSet.metablist));

% Loop over all metabolites
for iii = 1:length(metablist)
    MRS_temp         = MRS_opt;
    MRS_temp.metab   = metablist{iii};
    MRS_temp         = setupSequences(MRS_temp);  % Spin system, RF pulses, timings, propagators
    sim_signals(MRS_temp);                        % Saves a .mat file with all sub-spectra of this metabolite
end

toc;

%% Create the basis set
seq             = MRS_opt.seq;
if isfield(MRS_opt, 'editTarget')
    editTarget  = MRS_opt.editTarget;
else
    editTarget  = '';
end

% 1. If a measured macromolecule function was given, check whether it is
% compatible with the simulations and add it to the metabolite list
if exist('mmDef', 'var')
    if addMeasuredMM(mmDef, MRS_opt, save_dir)
        metablist = horzcat(metablist, 'MMmeas');
    end
end

% 2. Make the basis set without MM/lipid functions and export it to the
% LCModel .BASIS format
addMMFlag       = 0;
basis           = fit_makeBasis(save_dir, addMMFlag, seq, editTarget, MRS_opt.TE, MRS_opt.localization, MRS_opt.vendor, MRS_opt.addRefSinglet);
exportBasis(basis, MRS_opt, editTarget, metablist);

% 3. Create a basis set in .mat for Osprey (with MM and lipid functions)
addMMFlag       = 1;
delete([save_dir,'/BASIS_*']); % Remove the previous BASIS with MMFlag off
basis           = fit_makeBasis(save_dir, addMMFlag, seq, editTarget, MRS_opt.TE, MRS_opt.localization, MRS_opt.vendor, MRS_opt.addRefSinglet);

% 4. Zip the output folder
zip(fullfile(save_dir, MRS_opt.outputFile), save_dir);

end
