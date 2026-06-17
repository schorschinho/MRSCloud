function basis = run_simulations_cloud(save_dir, seqDefJSON, simOptsJSON, metabSetJSON, mmJSON)

% Start timer
tic;

% Parse the input JSON files
seqDef  = loadjson(seqDefJSON);
simOpts = loadjson(simOptsJSON);
metabSet = loadjson(metabSetJSON);
if nargin == 5
    mmDef = loadjson(mmJSON);
else
end

% 1a. Set up variables from sequence definition
MRS_opt.Bo              = seqDef.Bo;              % Field strength in Tesla
MRS_opt.vendor          = seqDef.vendor;          % Options: GE/Philips/Siemens/Universal_Philips/Universal_Siemens
MRS_opt.localization    = seqDef.localization;    % Options: PRESS/sLASER/STEAM/PRESS-MRSI
MRS_opt.implementation  = seqDef.implementation;  % Where does this sequence come from?
MRS_opt.seq             = seqDef.mega_or_hadam;   % Options: UnEdited/MEGA/HERMES/HERCULES
MRS_opt.TE              = seqDef.TE;              % Echo time
if isfield(seqDef, 'pulseTimings')                % Pulse timings (specifying the phase centers of pulses)
        MRS_opt.pulseTimings    = seqDef.pulseTimings; 
else
    if isfield(seqDef, 'TE1')                     % Time of first echo
        MRS_opt.TE1    = seqDef.TE1;
    else 
        if isfield(seqDef, 'TM')                  % If TM is provided, TE1 = TE
            MRS_opt.TM  = seqDef.TM;
            MRS_opt.TE1 = seqDef.TE;
        else
            error('Sequence definition needs to contain a vector of pulse timings (pulseTimings), mixing time (TM) or first sub-echo time (TE1)');
        end
    end
end

MRS_opt.pulseOrder      = seqDef.pulseOrder;      % Order of pulses (r = refocusing; e = editing);
MRS_opt.cohPWOrder      = seqDef.cohPWOrder;      % Coherence pathway selection order
MRS_opt.refocWaveform   = seqDef.refocWaveform;   % Name of the file containing the refocusing pulse waveform
MRS_opt.refocDuration   = seqDef.refocDuration;   % Duration of the refocusing pulse in ms
MRS_opt.refocFlipAngle  = seqDef.flipAngle;       % Flip angle of the refocusing pulse in degrees

% 1b. The following only for spectral editing experiments
if find(strcmpi(MRS_opt.seq, ["MEGA", "HERMES", "HERCULES"]))
    MRS_opt.editTarget      = seqDef.editTarget;        % Options: GABA/GSH/Lac/PE
    MRS_opt.editFreqs       = seqDef.editFreqs;         % Editing pulse frequencies (in ppm)
    
    % If only one editing pulse waveform is provided, assume it's the same in
    % all 2 or 4 experiments
    editWaveform    = seqDef.editWaveform;      % Name (or cell array of names) of the file(s) containing the editing pulse waveforms
    if ~iscell(editWaveform) || length(editWaveform) == 1
        if find(strcmpi(MRS_opt.seq, "MEGA"))
            MRS_opt.editWaveform{1} = editWaveform;
            MRS_opt.editWaveform{2} = editWaveform;
        else
            MRS_opt.editWaveform{1} = editWaveform;
            MRS_opt.editWaveform{2} = editWaveform;
            MRS_opt.editWaveform{3} = editWaveform;
            MRS_opt.editWaveform{4} = editWaveform;
        end
    else
        MRS_opt.editWaveform = editWaveform;
    end
    
    % If only one editing pulse duration is provided, assume it's the same in
    % all 2 or 4 experiments
    editDurations    = seqDef.editDurations;      % Duration (or cell array of durations) for the editing pulses
    if length(editDurations) == 1
        if find(strcmpi(MRS_opt.seq, "MEGA"))
            MRS_opt.editDurations(1) = editDurations;
            MRS_opt.editDurations(2) = editDurations;
        else
            MRS_opt.editDurations(1) = editDurations;
            MRS_opt.editDurations(2) = editDurations;
            MRS_opt.editDurations(3) = editDurations;
            MRS_opt.editDurations(4) = editDurations;
        end
    else
        MRS_opt.editDurations = editDurations;
    end

    % If only one editing pulse flip angle is provided, assume it's the same in
    % all 2 or 4 experiments
    editFlipAngle    = seqDef.editFlipAngle;      % Flip angle (or cell array of flip angles) for the editing pulses
    if length(editFlipAngle) == 1
        if find(strcmpi(MRS_opt.seq, "MEGA"))
            MRS_opt.editFlipAngle(1) = editFlipAngle;
            MRS_opt.editFlipAngle(2) = editFlipAngle;
        else
            MRS_opt.editFlipAngle(1) = editFlipAngle;
            MRS_opt.editFlipAngle(2) = editFlipAngle;
            MRS_opt.editFlipAngle(3) = editFlipAngle;
            MRS_opt.editFlipAngle(4) = editFlipAngle;
        end
    else
        MRS_opt.editFlipAngle = editFlipAngle;
    end
    
end

if isfield(seqDef, 'addRefSinglet')
    MRS_opt.addRefSinglet  = seqDef.addRefSinglet;  % Add a reference singlet at 0 ppm?
else
    MRS_opt.addRefSinglet  = 0;                     % Default: Do not add
end

% 2. Set up variables from simulation options
MRS_opt.centreFreq     = simOpts.centreFreq;        % Slice-selective carrier frequency ("delta frequency")
MRS_opt.Npts           = simOpts.samples;           % Number of time-domain samples in the signal
MRS_opt.sw             = simOpts.spectralWidth;     % Spectral width in Hz
spatialPoints          = simOpts.spatialPoints;     % Number of spatial points in all directions [x, y, z]
if length(spatialPoints) == 1
    % If only one value given, assume isotropic simulation
    MRS_opt.nX = spatialPoints;
    MRS_opt.nY = spatialPoints;
    MRS_opt.nZ = spatialPoints;
else
    MRS_opt.nX = spatialPoints(1);
    MRS_opt.nY = spatialPoints(2);
    MRS_opt.nZ = spatialPoints(3);
end
voxelDimensions         = simOpts.voxelDimensions;  % Nominal voxel dimensions in cm (determines which points of the grid will be averaged)
if length(voxelDimensions) == 1
    % If only one value given, assume isotropic simulation
    MRS_opt.thkX = voxelDimensions;
    MRS_opt.thkY = voxelDimensions;
    MRS_opt.thkZ = voxelDimensions;
else
    MRS_opt.thkX = voxelDimensions(1);
    MRS_opt.thkY = voxelDimensions(2);
    MRS_opt.thkZ = voxelDimensions(3);
end
fieldOfView            = simOpts.fieldOfView;       % Field of view in cm (i.e., spatial range of the grid)
if length(fieldOfView) == 1
    % If only one value given, assume isotropic simulation
    MRS_opt.fovX = fieldOfView;
    MRS_opt.fovY = fieldOfView;
    MRS_opt.fovZ = fieldOfView;
else
    MRS_opt.fovX = fieldOfView(1);
    MRS_opt.fovY = fieldOfView(2);
    MRS_opt.fovZ = fieldOfView(3);
end

MRS_opt.lw             = simOpts.lineBroadening;    % Exponential linebroadening applied to the data (in Hz)
MRS_opt.save_dir       = save_dir;
MRS_opt.outputFile     = simOpts.outputFile;
if ~exist(MRS_opt.save_dir, 'dir')
    mkdir(MRS_opt.save_dir);
end
delete([MRS_opt.save_dir, '/*.*']);

% 3. Add some default metabolites
defaultMetabs   = {'Cr', 'CrCH2', 'H2O', 'NAA'};
metablist       = unique(horzcat(defaultMetabs, metabSet.metablist));

%%%%%%%%%%%%%%%%%%%%
% % run this part for MATLAB R2013a or before
% c = parcluster('local'); % build the 'local' cluster object
% nw = c.NumWorkers;       % get the number of workers
% matlabpool (nw);         % assign the maximum number of available cores
%%%%%%%%%%%%%%%%%%%%

% Loop over all metabolites
for iii = 1:length(metablist)
    MRS_temp = MRS_opt;
    MRS_temp.metab                 = metablist{iii};
    MRS_temp                       = setupSequences(MRS_temp); % Gather some additional information - may need to fold some of the above in there
    
    %Simulate
    localization = MRS_opt.localization;
    seq          = MRS_opt.seq;
    if isfield(MRS_opt, 'editTarget')
        editTarget = MRS_opt.editTarget;
    else
        editTarget = '';
    end

    [MRS_temp,outA]                    = sim_signals(MRS_temp); %This function saves mat files for each sub-spectra simuation
    
%     switch(localization)
%         case 'PRESS'
%             if strcmp(seq, 'HERMES') || strcmp(seq, 'HERCULES')
%                 [MRS_temp,outA, outB, outC, outD]  = sim_signals(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             elseif strcmp(seq, 'MEGA')
%                 [MRS_temp,outA, outB]              = sim_signals(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             else
%                 [MRS_temp,outA]                    = sim_signals(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             end
%         case 'sLASER'
%             if strcmp(seq, 'HERMES') || strcmp(seq, 'HERCULES')
%                 [MRS_temp,outA, outB, outC, outD]  = sim_signals_sLASER(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             elseif strcmp(seq, 'MEGA')
%                 [MRS_temp,outA, outB]              = sim_signals_sLASER(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             else
%                 [MRS_temp,outA]                    = sim_signals_sLASER(MRS_temp); %This function saves mat files for each sub-spectra simuation
%             end
%     end
end % for metablist

% matlabpool close % only for MATLAB R2013a or before
toc;

%% Create the basis set

% 1. Collect the simulations and create an Osprey basis set (.mat)
addMMFlag       = 0;
vendor          = MRS_opt.vendor;
save_dir        = MRS_opt.save_dir;
TE              = MRS_opt.TE;
implementation  = MRS_opt.implementation;

% 2. If specified, run some checks to make sure whether the macromolecule 
% basis function is compatible:
if exist('mmDef')
    % Start with the default, only to be set to 0 if one of the ifs below
    % hits an exclusion criterion
    addMeasuredMM = 1;
    numbersToCompare = {'Bo','TE'};
    for cc = 1:length(numbersToCompare)
        diffValues = abs(mmDef.(numbersToCompare{cc}) - MRS_opt.(numbersToCompare{cc}));
        maxValue = max(mmDef.(numbersToCompare{cc}), MRS_opt.(numbersToCompare{cc}));
        if diffValues/maxValue > 0.03
            fprintf('CRITICAL: %s differs by more than 3%% between simulations (%1.2f) and measured MM (%1.2f). Choose a better-suited MM! \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
            addMeasuredMM = addMeasuredMM*0;
        elseif diffValues/maxValue < 0.03 && diffValues/maxValue > 0.001
            fprintf('WARNING: %s differs by more than 0.1, but less than %% between simulations (%1.2f) and measured MM (%1.2f). \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
            addMeasuredMM = addMeasuredMM*1;
        else
            fprintf('SUCCESS: %s differs by less than 0.1%% between simulations (%1.2f) and measured MM (%1.2f). \n', numbersToCompare{cc}, MRS_opt.(numbersToCompare{cc}), mmDef.(numbersToCompare{cc}));
            addMeasuredMM = addMeasuredMM*1;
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
    
    % Decide and load MM
    if addMeasuredMM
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
        
        % Save
        % Append the metabolite list
        metablist = horzcat(metablist, 'MMmeas');
        % Fill a few fields
        MM.name = 'MMmeas';
        MM.linewidth = NAA.linewidth;
        MMoutputFile = strrep(whichNAASim.name, 'NAA', 'MMmeas');
        saveMMTo = fullfile(whichNAASim.folder, MMoutputFile);
        save(saveMMTo, 'MM');
        
        fprintf('Measured basis function added. \n');
    else
        fprintf('No measured MM basis function added because of a critical parameter mismatch. \n');
    end

end

% Make the basis set
[basis]         = fit_makeBasis(save_dir, addMMFlag, seq, editTarget, TE, localization, vendor, MRS_opt.addRefSinglet);

% 3. Export to LCModel .basis format
basis.vendor    = vendor;
basis.seq       = seq;
basis.localization = localization;

switch seq
    case 'UnEdited'
        subspec = 1;
        subspecName = {''};
    case 'MEGA'
        subspec = [1 2 3 4];
        subspecName = {'off','on','diff1','sum'};
    case 'HERMES'
        subspec = [1 2 3 4 5 6 7];
        subspecName = {'a','b','c','d','diff1','diff2','sum'};
    case 'HERCULES'
        subspec = [1 2 3 4 5 6 7];
        subspecName = {'a','b','c','d','diff1','diff2','sum'};
end

for ss = 1:length(subspec)

    if strcmp(editTarget, '')
        spacer = '';
    else
        spacer = '_';
    end

    outfile   = fullfile(save_dir, [round(num2str(MRS_opt.Bo)) 'T_' vendor '_' seq '_' localization '_' implementation '_' editTarget spacer 'TE' num2str(TE) '_' subspecName{ss} '.BASIS']);
    RF        = io_writelcmBASIS(basis,outfile,vendor,seq,metablist,subspec(ss));

    % generate plot of metabolite signal from basis set
    out = fit_plotBasis(basis, ss, 1);
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'mfig');
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'pdf');
    close;
end

% create a basis set in .mat for Osprey
addMMFlag       = 1;
delete([save_dir,'/BASIS_*']); % Remove the previous BASIS with MMFlag off
[basis]         = fit_makeBasis(save_dir, addMMFlag, seq, editTarget, TE, localization, vendor, MRS_opt.addRefSinglet);

% zip outputfile
zipname = MRS_opt.outputFile;
zip(fullfile(save_dir, zipname),save_dir);

end % end of the function
