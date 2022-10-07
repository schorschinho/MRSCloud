function basis = run_simulations_cloud(seqDefJSON, simOptsJSON, metabSetJSON)

% Start timer
tic;

% Parse the input JSON files
seqDef  = loadjson(seqDefJSON);
simOpts = loadjson(simOptsJSON);
metabSet = loadjson(metabSetJSON);



% 1a. Set up variables from sequence definition
MRS_opt.Bo              = seqDef.Bo;              % Field strength in Tesla
MRS_opt.vendor          = seqDef.vendor;          % Options: GE/Philips/Siemens/Universal_Philips/Universal_Siemens
MRS_opt.localization    = seqDef.localization;    % Options: PRESS/sLASER/STEAM
MRS_opt.implementation  = seqDef.implementation;  % Where does this sequence come from?
MRS_opt.seq             = seqDef.mega_or_hadam;   % Options: UnEdited/MEGA/HERMES/HERCULES
MRS_opt.TE              = seqDef.TE;              % Echo time
if isfield(seqDef, 'pulseTimings')                % Pulse timings (specifying the phase centers of pulses)
        MRS_opt.pulseTimings    = seqDef.pulseTimings; 
else
    if isfield(seqDef, 'TE1')                     % Time of first echo
        MRS_opt.TE1    = seqDef.TE1;              
    else
        error('Sequence definition needs to contain a vector of pulse timings (pulseTimings) or first sub-echo time (TE1)'); 
    end
end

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
    end
    
    % If only one editing pulse duration is provided, assume it's the same in
    % all 2 or 4 experiments
    editDurations    = seqDef.editDurations;      % Duration (or cell array of durations) for the editing pulses
    if ~iscell(editDurations)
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
    if ~iscell(editFlipAngle)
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

% 2. Set up variables from simulation options
MRS_opt.centreFreq     = simOpts.centreFreq;        % Slice-selective carrier frequency ("delta frequency")
MRS_opt.Npts           = simOpts.samples;           % Number of time-domain samples in the signal
MRS_opt.sw             = simOpts.spectralWidth;     % Spectral width in Hz
spatialPoints           = simOpts.spatialPoints;    % Number of spatial points in all directions [x, y, z]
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
MRS_opt.save_dir       = simOpts.save_dir;
MRS_opt.outputFile     = simOpts.outputFile;
if ~exist(MRS_opt.save_dir, 'dir')
       mkdir(MRS_opt.save_dir)
end
delete([MRS_opt.save_dir, '/*']);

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

%% create basis set

% create a basis set in .BASIS format for LCModel
addMMFlag       = 0;
vendor          = vendor{1,1};
sequence        = mega_or_hadam{1,1};
localization    = localization{1,1};
editTarget      = seqDef.editTarget{1:1};

[basis]         = fit_makeBasis(save_dir, addMMFlag, sequence, editTarget, TE, localization, vendor);
basis.vendor    = seqDef.vendor;
basis.seq       = seqDef.mega_or_hadam;
basis.localization = seqDef.localization;

switch sequence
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
    outfile   = fullfile(save_dir, ['LCModel_' vendor '_' sequence '_' localization '_' editTarget '' num2str(TE) '_' subspecName{ss} '' '.BASIS']);
    %basis.fids = conj(BASIS_MRSCloud2.fids(:,:)); % scnh, Jan 11, 2022
    RF        = io_writelcmBASIS(basis,outfile,vendor,sequence,metablist,subspec(ss));

    % generate plot of metabolite signal from basis set
    out = fit_plotBasis(basis, ss, 1);
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'mfig');
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'pdf');
    close;
end

% create a basis set in .mat for Osprey
addMMFlag       = 1;
delete([save_dir,'/BASIS_*']); % Remove the previous BASIS with MMFlag off
[basis]         = fit_makeBasis(save_dir, addMMFlag, sequence, editTarget, TE, localization, vendor);

% zip outputfile
zipname = outputFile;
zip(zipname,save_dir);

end % end of the function
