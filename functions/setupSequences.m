function MRS_opt = setupSequences(MRS_opt)

% Constants
gamma           = 42577000; % gyromagnetic ratio (1H = 42.58 MHz/T)

% Load the spin system definitions and pick the spin system of choice
spinSys         = MRS_opt.metab;
load spinSystems
sys=eval(['sys' spinSys]);
for k=1:length(sys)
    sys(k).shifts   = sys(k).shifts-MRS_opt.centreFreq;
end
MRS_opt.sys=sys;

% 1a. Set up variables from sequence definition
Bo              = MRS_opt.Bo;              % Field strength in Tesla
vendor          = MRS_opt.vendor;          % Options: Philips, Siemens, GE
seq             = MRS_opt.seq;             % Options: UnEdited/MEGA/HERMES/HERCULES
localization    = MRS_opt.localization;    % Options: PRESS/sLASER/STEAM
implementation  = MRS_opt.implementation;
TE              = MRS_opt.TE;              % Echo time
refocWaveform   = MRS_opt.refocWaveform;   % Name of the file containing the refocusing pulse waveform
refocDuration   = MRS_opt.refocDuration;   % Duration of the refocusing pulse in ms
refocFlipAngle  = MRS_opt.refocFlipAngle;  % Flip angle of the refocusing pulse in degrees
centreFreq      = MRS_opt.centreFreq;      % Slice-selective carrier frequency ("delta frequency")

% 1b. The following only for spectral editing experiments
if find(strcmpi(MRS_opt.seq, ["MEGA", "HERMES", "HERCULES"]))
    editTarget      = MRS_opt.editTarget;        % Options: GABA/GSH/Lac/PE
    editWaveform    = MRS_opt.editWaveform;      % Editing pulse waveforms
    editFreqs       = MRS_opt.editFreqs;         % Editing pulse frequencies (in ppm)
    editDurations   = MRS_opt.editDurations;     % Editing pulses durations (in ms)
    editFlipAngle   = MRS_opt.editFlipAngle;     % Editing pulses flip angles (in degrees)
end

% Set up the spatial position grid
if MRS_opt.nX>1
    MRS_opt.x       = linspace(-MRS_opt.fovX/2,MRS_opt.fovX/2,MRS_opt.nX); %X positions to simulate [cm]
else
    MRS_opt.x=0;
end
if MRS_opt.nY>1
    MRS_opt.y       = linspace(-MRS_opt.fovY/2,MRS_opt.fovY/2,MRS_opt.nY); %X positions to simulate [cm]
else
    MRS_opt.y=0;
end
if MRS_opt.nZ>1
    MRS_opt.z       = linspace(-MRS_opt.fovZ/2,MRS_opt.fovZ/2,MRS_opt.nZ); %X positions to simulate [cm]
else
    MRS_opt.z=0;
end

% Load refocusing waveform
switch refocWaveform
    case 'gtst1203_sp.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref',0);
        % refocDuration     = 6.89;
        % refRF.tbw = 1.412*refocDuration; %BW50 (kHz) * dur (ms)%1.354
        refRF=rf_resample(refRF,100);
    case 'orig_refoc_mao_100_4.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref',0);
        %refocDuration     = 4.4;
        %refRF.tbw = 1.31*refocDuration;  %BW50 (kHz) * dur (ms)
    case 'GE_rfa_3.9ms.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref',0);
        %refocDuration     = 5.2;
        %refRF.tbw = 1.11*refocDuration;  %BW50 (kHz) * dur (ms)
        refRF=rf_resample(refRF,100);
    case 'univ_eddenrefo.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref',0);
        %refocDuration     = 7.0;
        %refRF.tbw = 1.342*refocDuration; %BW50 (kHz) * dur (ms)
    case 'GOIA'
        load Philips_GOIA_WURST_100pts.mat;
        refRF      = Sweep2;
        refocDuration      = 4.5; % (ms)
        BW         = 8; % (kHz)
        refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
        refRF.f0   = 0;
        %refRF.isGM = 1; %is the pulse gradient mdoulated? - 02262020 SH
        refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
    case 'GE_GOIA_WURST'
        load GE_GOIA_WURST_100pts.mat;
        refRF      = Sweep_GE_100;
        refocDuration      = 4.5; % (ms)
        BW         = 10; % (kHz)
        refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
        refRF.f0   = 0;
        %refRF.isGM = 1; 
        refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
    case 'FOCI.nmrw'
        refRF      = io_loadRFwaveform(refocWaveform,'ref',0);

end
MRS_opt.refRF       = refRF;

% Load editing pulse waveforms and shift editing pulses to their
% frequencies
if strcmp(MRS_opt.seq, 'HERCULES')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    editRF{3}             = io_loadRFwaveform(editWaveform{3},'inv',0);
    editRF{4}             = io_loadRFwaveform(editWaveform{4},'inv',0);
    editRF{3}.tw1         = 1.8107;
    editRF{4}.tw1         = 1.8107;
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);  
    MRS_opt.editRF{3}   = rf_freqshift(editRF{3},editDurations(3),(centreFreq-editFreqs(3))*Bo*gamma/1e6);  
    MRS_opt.editRF{4}   = rf_freqshift(editRF{4},editDurations(4),(centreFreq-editFreqs(4))*Bo*gamma/1e6);
elseif strcmp(MRS_opt.seq, 'HERMES')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    editRF{3}             = io_loadRFwaveform(editWaveform{3},'inv',0);
    editRF{3}.tw1         = editRF{2}.tw1*2;
    editRF{4}             = io_loadRFwaveform(editWaveform{4},'inv',0);
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);  
    MRS_opt.editRF{3}   = rf_freqshift(editRF{3},editDurations(3),(centreFreq-editFreqs(3))*Bo*gamma/1e6);  
    MRS_opt.editRF{4}   = rf_freqshift(editRF{4},editDurations(4),(centreFreq-editFreqs(4))*Bo*gamma/1e6);
elseif strcmp(MRS_opt.seq, 'MEGA')
    editRF{1}             = io_loadRFwaveform(editWaveform{1},'inv',0);
    editRF{2}             = io_loadRFwaveform(editWaveform{2},'inv',0);
    MRS_opt.editRF{1}   = rf_freqshift(editRF{1},editDurations(1),(centreFreq-editFreqs(1))*Bo*gamma/1e6); 
    MRS_opt.editRF{2}   = rf_freqshift(editRF{2},editDurations(2),(centreFreq-editFreqs(2))*Bo*gamma/1e6);
end

% Set up gradients
MRS_opt.Gx          = (refRF.tbw/(refocDuration/1000))/(gamma*MRS_opt.thkX/10000); %[G/cm]
MRS_opt.Gy          = (refRF.tbw/(refocDuration/1000))/(gamma*MRS_opt.thkY/10000); %[G/cm]

%Calculate Hamiltonian matrices and starting density matrix.
[H,d]=sim_Hamiltonian_mgs(sys,Bo);
MRS_opt.H = H;
MRS_opt.d = d;

% Work out the timing of the sequence
if isfield(MRS_opt, 'pulseTimings')
    
        % Ideally, exact pulse timings were defined in the sequence definition
        pulseTimings    = MRS_opt.pulseTimings;     % Pulse timings (specifying phase centers of pulses)
        
        % In that case, we only need to subtract them progressively:
        taus = zeros(size(pulseTimings));
        for kk = 1:length(pulseTimings)+1
            if kk == 1
                taus(kk) = pulseTimings(kk);
            elseif kk == length(pulseTimings)+1
                taus(kk) = TE - pulseTimings(end);
            else
                taus(kk) = pulseTimings(kk) - pulseTimings(kk-1);
            end
        end
        assert(sum(taus) == TE, 'sum of taus (time differences between phase centers of pulses, %d ms) does not agree with specified echo time (%d ms)!', sum(taus), TE);
        
        % Calculate delays between end of a pulse and start of the next
        delays=zeros(size(taus));
        switch seq
            case 'UnEdited'
                switch localization
                    case 'PRESS'
                        delays(1)=taus(1)-refocDuration/2;
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=TE-refocDuration/2;
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 2*refocDuration;
                    case 'sLASER'
                        delays(1)=taus(1)-(refocDuration/2);
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=taus(3)-refocDuration;
                        delays(4)=taus(4)-refocDuration;
                        delays(5)=taus(5)-(refocDuration/2);
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 4*refocDuration;
                end
            case {'MEGA','HERMES','HERCULES'}
                % If editing pulses have different durations, use the
                % maximum one
                maxEditDuration = max(editDurations);
                switch localization
                    case 'PRESS'
                        % Order is clear:
                        % refoc-edit-refoc-edit-readout
                        delays(1) = taus(1)-(refocDuration/2);
                        delays(2) = taus(2)-((refocDuration+maxEditDuration)/2);
                        delays(3) = taus(3)-((maxEditDuration+refocDuration)/2);
                        delays(4) = taus(4)-((refocDuration+maxEditDuration)/2);
                        delays(5) = taus(5)-(maxEditDuration/2);
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 2*refocDuration + 2*maxEditDuration;
                    case 'sLASER'
                        % For now, assuming the order:
                        % refoc-edit-refoc-refoc-refoc-edit-readout
                        delays(1)=taus(1)-(refocDuration/2);
                        delays(2)=taus(2)-((refocDuration+maxEditDuration)/2);
                        delays(3)=taus(3)-((maxEditDuration+refocDuration)/2);
                        delays(4)=taus(4)-((refocDuration+refocDuration)/2);
                        delays(5)=taus(5)-((refocDuration+refocDuration)/2);
                        delays(6)=taus(6)-((refocDuration+maxEditDuration)/2);
                        delays(7)=taus(7)-(maxEditDuration/2);
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 4*refocDuration + 2*maxEditDuration;
                end
                
                
        end
        
        % Sanity check
        assert(sum(delays) + totalPulseDuration == TE, 'sum of total pulse durations and total delays (%d ms) does not agree with specified echo time (%d ms)!', sum(delays) + totalPulseDuration, TE);
        
        % Calculate sub-echo times
        TE1             = 2*taus(1);
        TE2             = TE - TE1;
        % Save all important timing parameters
        MRS_opt.delays  = delays;
        MRS_opt.taus    = taus;
        MRS_opt.subTEs  = [TE1 TE2];
        
else
        % If only TE1 was provided, we'll need some guesswork
        TE1     = MRS_opt.TE1;             % Time of first echo
        TE2     = TE - TE1;
        
        switch seq
            case 'UnEdited'
                switch localization
                    case 'PRESS'
                        % In a previous version of the code, 'taus' was
                        % defined as the set of sub-echo times for PRESS.
                        % It should *always* be the set of time difference between
                        % phase centers of successive pulses instead.
                        taus = [TE1/2 (TE1/2 + TE2/2) (TE2/2)];
                        delays(1)=taus(1)-refocDuration/2;
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=TE-refocDuration/2;
                    case 'sLASER'
                        % Don't know any better for now than to guess here
                        tau1=(TE/4)/2;
                        tau2=TE/4;
                        tau3=TE/4;
                        tau4=TE/4;
                        tau5=(TE/4)/2;
                        taus = [tau1,tau2,tau3,tau4,tau5];
                        
                        delays=zeros(size(taus));
                        delays(1)=taus(1)-(refocDuration/2);
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=taus(3)-refocDuration;
                        delays(4)=taus(4)-refocDuration;
                        delays(5)=taus(5)-(refocDuration/2);
                end

                if sum(delays<0)
                    error(['ERROR! The following taus are too short: ' num2str(find(delays<0)) '.']);
                end
                if taus(1)<MRS_opt.refTp/1000
                    error('ERROR:  Echo-time 1 cannot be less than duration of refocusing pulse! ABORTING!!');
                end
                if taus(2)<MRS_opt.refTp/1000
                    error('ERROR:  Echo-time 2 cannot be less than duration of refocusing pulse! ABORTING!!');
                end
                
            case {'MEGA','HERMES','HERCULES'}
                
                % ********************PARAMETERS**********************************
                % set up exact timing - based on 'normal' pulse set on Philips 3T - SH 07252019
                taus = [TE1/2,...                                  %middleEXC pulse to middleREFOC1
                    ((TE/2 + TE1/2)/2)-TE1/2,...                   %middleREFOC1 to middle 1st EDITING
                    (TE/2+TE1/2)-((TE/2 + TE1/2)/2),...            %middle 1st EDITING to middle REFOC2
                    (3*TE/4 + TE1/4)-((TE/2+TE1/2)),...            %middle REFOC2 to middle 2nd EDITING
                    TE-(3*TE/4 + TE1/4)];                          %middle 2nd EDITING to the start of readout
                % ********************SET UP SIMULATION**********************************
                
                %Calculate new delays by subtracting the pulse durations from the taus
                %vector;
                
                % If editing pulses have different durations, use the
                % maximum one
                maxEditDuration = max(editDurations);
                
                delays(1) = taus(1)-(refocDuration/2);
                delays(2) = taus(2)-(refocDuration/2+maxEditDuration/2);
                delays(3) = taus(3)-(maxEditDuration/2+refocDuration/2);
                delays(4) = taus(4)-(refocDuration/2+maxEditDuration/2);
                delays(5) = taus(5)-(maxEditDuration/2);
                
                if sum(delays<0)
                    error(['ERROR! The following taus are too short: ' num2str(find(delays<0)) '.']);
                end
                
        end % scnh

        % Save all important timing parameters
        MRS_opt.delays  = delays;
        MRS_opt.taus    = taus;
        MRS_opt.subTEs  = [TE1 TE2];
        
end


fprintf('########## MRSCloud Simulation ##########\n');
fprintf('### Sequence parameters ###\n');
fprintf('Vendor: %s\n', vendor);
fprintf('Sequence: %s\n', seq);
fprintf('Localization: %s\n', localization);
fprintf('Implementation: %s\n', implementation);
fprintf('Echo time: %2.2f ms\n', TE);
fmt = ['taus (timings between phase centers of pulses in ms): [', repmat('%2.2f, ', 1, numel(taus)-1), '%2.2f]\n'];
fprintf(fmt, taus);
fprintf('Refocusing pulse waveform: %s\n', refocWaveform);
fprintf('Refocusing pulse duration: %2.2f ms\n', refocDuration);
fprintf('Refocusing pulse flip angle: %2.2f degrees\n', refocFlipAngle);
fprintf('Refocusing gradient strength: %2.2f G/cm\n', MRS_opt.Gx);
if strcmpi(seq, ['MEGA', 'HERMES', 'HERCULES'])
    for rr = 1:length(editRF)
        fprintf('Editing pulse %d waveform: %s\n', rr, editWaveform{rr});
        fprintf('Editing pulse %d frequency: %2.2f ppm\n', rr, editFreqs(rr));
        fprintf('Editing pulse %d duration: %2.2f ms\n', rr, editDurations(rr));
        fprintf('Editing pulse %d flip angle: %2.2f degrees\n', rr, editFlipAngle{rr});
    end
end
fprintf('### Simulation parameters ###\n');
fprintf('Number of spatial points in x direction: %2.2f\n', MRS_opt.nX);
fprintf('Number of spatial points in y direction: %2.2f\n', MRS_opt.nY);
fprintf('Voxel size in x direction (cm): %2.2f\n', MRS_opt.thkX);
fprintf('Voxel size in y direction (cm): %2.2f\n', MRS_opt.thkY);
fprintf('Field of view in x direction (cm): %2.2f\n', MRS_opt.fovX);
fprintf('Field of view in y direction (cm): %2.2f\n', MRS_opt.fovY);
fprintf('Number of time-domain samples: %d\n', MRS_opt.Npts);
fprintf('Spectral width (Hz): %d\n', MRS_opt.sw);

% Create the propagators for the refocusing pulse ONLY in the X direction with an assumption x=y, i.e., the voxel is isotropic
parfor X=1:length(MRS_opt.x)  %Use this if you do have the MATLAB parallel processing toolbox
    % Input arguments: (H,RF,Tp,flipAngle,phase,dfdx,grad)
    [Qrefoc{X}]  = calc_shapedRF_propagator_refoc(H, refRF, refocDuration, refocFlipAngle, 0, MRS_opt.y(X), MRS_opt.Gx);
end
MRS_opt.Qrefoc = Qrefoc;

% Create the propagators for the editing pulses
if strcmpi(seq, ['MEGA', 'HERMES', 'HERCULES'])
    
    MRS_opt.QoutONA    = calc_shapedRF_propagator_edit(MRS_opt.H,editRF{1},editDurations(1),editFlipAngle{1},0);
    MRS_opt.QoutONB    = calc_shapedRF_propagator_edit(MRS_opt.H,editRF{2},editDurations(2),editFlipAngle{2},0);
    
    if strcmp(MRS_opt.seq, 'HERCULES') || strcmp(MRS_opt.seq, 'HERMES')
        
        MRS_opt.QoutONC    = calc_shapedRF_propagator_edit(MRS_opt.H,editRF{3},editDurations(3),editFlipAngle{3},0);
        MRS_opt.QoutOND    = calc_shapedRF_propagator_edit(MRS_opt.H,editRF{4},editDurations(4),editFlipAngle{4},0);
        
    end
    
end
    
end










% % Define the pulse waveforms here
% THIS SHOULD ALL HAPPEN IN THE JSON FILES
% LEAVING IN FOR REFERENCE
% switch(vendor{1})
%     case 'Philips'
%         if strcmp(MRS_opt.localization, 'PRESS')
%             refocWaveform           = 'gtst1203_sp.pta';     % name of refocusing pulse waveform.
%         else % sLASER GOIA pulse
%             refocWaveform           = 'GOIA';                % name of refocusing pulse waveform.
%         end
%         
% %         if ~strcmp(MRS_opt.seq, 'UnEdited')
% %             if strcmp(MRS_opt.seq, 'HERCULES')
% %                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [4.58ppm]
% %                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta';  % name of 2nd single editing pulse waveform. [4.18ppm]
% %                 editWaveform3       = 'dl_Philips_4_58_1_90.pta';   % name of 1st dual editing pulse waveform. [4.58ppm 1.90ppm]
% %                 editWaveform4       = 'dl_Philips_4_18_1_90.pta';   % name of 2nd dual editing pulse waveform. [4.18ppm 1.90ppm]
% %             elseif strcmp(MRS_opt.seq, 'HERMES')
% %                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [4.56ppm]
% %                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta';  % name of 2nd single editing pulse waveform. [1.9ppm]
% %                 editWaveform3       = 'dl_Philips_4_56_1_90.pta';   % name of 1st dual editing pulse waveform. [4.56ppm 1.90ppm]
% %                 editWaveform4       = 'sg100_100_0_14ms_88hz.pta';  % name of non-editing pulse waveform. [non-editing]
% %             else                                                    % MEGA PRESS
% %                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [1.9ppm]
% %                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [7.5ppm]
% %             end
% %         end
%         
%     case 'Siemens'
%         if strcmp(MRS_opt.localization, 'PRESS')
%             refocWaveform           = 'orig_refoc_mao_100_4.pta';      % name of refocusing pulse waveform.
%         else % sLASER GOIA pulse
%             refocWaveform           = 'GOIA';                          % name of refocusing pulse waveform.
%         end
%         
% %         if ~strcmp(MRS_opt.seq, 'UnEdited')
% %             if strcmp(MRS_opt.seq, 'HERCULES')
% %                 editWaveform1       = 'Siemens_filtered_editing.pta';  % name of 1st single editing pulse waveform. [4.58ppm]
% %                 editWaveform2       = 'Siemens_filtered_editing.pta';  % name of 1st single editing pulse waveform. [4.18ppm]
% %                 editWaveform3       = 'dl_Siemens_4_58_1_90.pta';      % name of 1st single editing pulse waveform. [4.58ppm 1.90ppm]
% %                 editWaveform4       = 'dl_Siemens_4_18_1_90.pta';      % name of 1st single editing pulse waveform. [4.18ppm 1.90ppm]
% %             elseif strcmp(MRS_opt.seq, 'HERMES')
% %                 editWaveform1       = 'Siemens_filtered_editing.pta';  % name of 1st single editing pulse waveform. [4.56ppm]
% %                 editWaveform2       = 'Siemens_filtered_editing.pta';  % name of 2nd single editing pulse waveform. [1.90ppm]
% %                 editWaveform3       = 'dl_Siemens_4_56_1_90.pta';      % name of 1st dual editing pulse waveform. [4.56ppm 1.90ppm]
% %                 editWaveform4       = 'Siemens_filtered_editing.pta';  % name of non-editing pulse waveform. [non-editing]
% %             else % MEGA PRESS
% %                 editWaveform1       = 'Siemens_filtered_editing.pta';  % name of 1st single editing pulse waveform. [1.9ppm]
% %                 editWaveform2       = 'Siemens_filtered_editing.pta';  % name of 1st single editing pulse waveform. [7.5ppm]
% %             end
% %         end
%         
%     case 'GE'
%         if strcmp(MRS_opt.localization, 'PRESS')
%             refocWaveform           = 'GE_rfa_3.9ms.pta';                % name of refocusing pulse waveform.
%         else % sLASER GOIA pulse
%             refocWaveform           = 'GE_GOIA_WURST';                % name of refocusing pulse waveform.
%         end
%         
%         if ~strcmp(MRS_opt.seq, 'GE')
%             if strcmp(MRS_opt.seq, 'HERCULES')
%                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta'; %'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [4.58ppm]
%                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta'; %'sg100_100_0_14ms_88hz.pta';  % name of 2nd single editing pulse waveform. [4.18ppm]
%                 editWaveform3       = 'dl_Philips_4_58_1_90.pta';   % name of 1st dual editing pulse waveform. [4.58ppm 1.90ppm]
%                 editWaveform4       = 'dl_Philips_4_18_1_90.pta';   % name of 2nd dual editing pulse waveform. [4.18ppm 1.90ppm]
%             elseif strcmp(MRS_opt.seq, 'HERMES')
%                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [4.56ppm]
%                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta';  % name of 2nd single editing pulse waveform. [1.9ppm]
%                 editWaveform3       = 'dl_Philips_4_56_1_90.pta';   % name of 1st dual editing pulse waveform. [4.56ppm 1.90ppm]
%                 editWaveform4       = 'sg100_100_0_14ms_88hz.pta';  % name of non-editing pulse waveform. [non-editing]
%             else                                                    % MEGA PRESS
%                 editWaveform1       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [1.9ppm]
%                 editWaveform2       = 'sg100_100_0_14ms_88hz.pta';  % name of 1st single editing pulse waveform. [7.5ppm]
%             end
%         end
%         
%     case 'Universal_Philips'
%         if strcmp(MRS_opt.localization, 'PRESS')
%             refocWaveform           = 'univ_eddenrefo.pta';        % name of refocusing pulse waveform.
%         else % sLASER GOIA pulse
%             refocWaveform           = 'GOIA';                      % name of refocusing pulse waveform.
%         end
%         
%         if ~strcmp(MRS_opt.seq, 'UnEdited')
%             if strcmp(MRS_opt.seq, 'HERCULES')
%                 editWaveform1       = 'sl_univ_pulse.pta';         % name of 1st single editing pulse waveform. [4.58ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';         % name of 1st single editing pulse waveform. [4.18ppm]
%                 editWaveform3       = 'dl_Philips_4_58_1_90.pta';  % name of 1st single editing pulse waveform. [4.58ppm 1.90ppm]
%                 editWaveform4       = 'dl_Philips_4_18_1_90.pta';  % name of 1st single editing pulse waveform. [4.18ppm 1.90ppm]
%             elseif strcmp(MRS_opt.seq, 'HERMES')
%                 editWaveform1       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [4.56ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [1.90ppm]
%                 editWaveform3       = 'dl_Philips_univ_4_56_1_90.pta'; % name of 1st dual editing pulse waveform. [4.56ppm 1.90ppm]
%                 editWaveform4       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [non-editing]
%             else                                                       % MEGA PRESS
%                 editWaveform1       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [1.9ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [7.5ppm]
%             end
%         end
%         
%     case 'Universal_Siemens'
%         if strcmp(MRS_opt.localization, 'PRESS')
%             refocWaveform           = 'univ_eddenrefo.pta';        % name of refocusing pulse waveform.
%         else % sLASER GOIA pulse
%             refocWaveform           = 'GOIA';                      % name of refocusing pulse waveform.
%         end
%         
%         if ~strcmp(MRS_opt.seq, 'UnEdited')
%             if strcmp(MRS_opt.seq, 'HERCULES')
%                 editWaveform1       = 'sl_univ_pulse.pta';         % name of 1st single editing pulse waveform. [4.58ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';         % name of 1st single editing pulse waveform. [4.18ppm]
%                 editWaveform3       = 'dl_Siemens_4_58_1_90.pta';  % name of 1st single editing pulse waveform. [4.58ppm 1.90ppm]
%                 editWaveform4       = 'dl_Siemens_4_18_1_90.pta';  % name of 1st single editing pulse waveform. [4.18ppm 1.90ppm]
%             elseif strcmp(MRS_opt.seq, 'HERMES')
%                 editWaveform1       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [4.56ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [1.90ppm]
%                 editWaveform3       = 'dl_Siemens_4_56_1_90.pta'; % name of 1st dual editing pulse waveform. [4.56ppm 1.90ppm]
%                 editWaveform4       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [non-editing]
%             else                                                       % MEGA PRESS
%                 editWaveform1       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [1.9ppm]
%                 editWaveform2       = 'sl_univ_pulse.pta';             % name of 1st single editing pulse waveform. [7.5ppm]
%             end
%         end
% end

% THIS ALSO HAPPENS IN THE JSON FILES
% % Define frequency parameters for editing targets
% 
% if ~strcmp(MRS_opt.seq, 'UnEdited')
%     editOnFreq1             = MRS_opt.editON{1};    % Center frequency of 1st editing experiment [ppm]
%     editOnFreq2             = MRS_opt.editON{2};    % Center frequency of 2nd editing experiment [ppm]
%     if ~strcmp(MRS_opt.seq, 'MEGA')
%         editOnFreq3         = MRS_opt.editON{3};    % Center frequency of 3rd HERMES/HERCULES experiment [ppm]
%         editOnFreq4         = MRS_opt.editON{4};    % Center frequency of 4th HERMES/HERCULES experiment [ppm]
%     end
%     MRS_opt.editOnFreq1 = editOnFreq1;
%     MRS_opt.editOnFreq2 = editOnFreq2;
%     if ~strcmp(MRS_opt.seq, 'MEGA')
%         MRS_opt.editOnFreq3 = editOnFreq3;
%         MRS_opt.editOnFreq4 = editOnFreq4;
%     end
% end

% Define pulse durations and flip angles specific for every vendor
% if strcmp(vendor, 'Siemens')
%     refocDuration = 7.0;         % Siemens univ_eddenrefo, duration of refocusing pulses [ms], set to zero for hard pulse
% else
%     refocDuration = 6.8944;      % Philips gtst1203_sp and univ_eddenrefo
% end
% 
% MRS_opt.refocDuration       = refocDuration;              % duration of refocusing pulses [ms], set to zero for hard pulse

% THIS ALSO HAPPENS IN THE JSON
% if ~strcmp(MRS_opt.seq, 'UnEdited')
%     switch(vendor{1})
%         case 'Philips'
%             TE1                 = 7*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%         case 'Siemens'
%             TE1                 = 7.75*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%         case 'GE'
%             TE1                 = 7.35*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%         case {'Universal_Philips','Universal_Siemens'}
%             TE1                 = 6.55*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%     end
% else
%     switch(vendor{1})
%         case 'Philips'
%             TE1                 = 8.15*2;%7.41*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%             MRS_opt.TE2         = MRS_opt.TEs{1}-TE1; % scnh setup TE2
%         case 'Siemens'
%             TE1                 = 8.2*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%             MRS_opt.TE2         = MRS_opt.TEs{1}-TE1; % scnh setup TE2
%         case 'GE'
%             TE1                 = 7.35*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%             MRS_opt.TE2         = MRS_opt.TEs{1}-TE1; % scnh setup TE2
%         case {'Universal_Philips','Universal_Siemens'}
%             TE1                 = 7.0*2;           % TE1 [ms]
%             MRS_opt.TE1         = TE1;              % TE1 [ms]
%             MRS_opt.TE2         = MRS_opt.TEs{1}-TE1; % scnh setup TE2
%     end
% end

% if ~strcmp(MRS_opt.seq, 'UnEdited')
%     TE = str2double(string(MRS_opt.TEs));
%     if TE<80
%         editTp1             = 14;               % If TE<80 for MEGA, editTp is 14 [ms]
%         editTp2             = 14;               % If TE<80 for MEGA, editTp is 14 [ms]
%     else
%         editTp1             = 20;               % duration of 1st editing pulse [ms]
%         editTp2             = 20;               % duration of 2nd editing pulse [ms
%     end
%     if ~strcmp(MRS_opt.seq, 'MEGA')
%         editTp3             = 20;               % duration of 2nd editing pulse [ms]
%         editTp4             = 20;               % duration of 2nd editing pulse [ms]
%     end
%     MRS_opt.editTp      = editTp1;
%     MRS_opt.editTp1     = editTp1;               % duration of 1st editing pulse [ms]
%     MRS_opt.editTp2     = editTp2;               % duration of 2nd editing pulse [ms]
%     if ~strcmp(MRS_opt.seq, 'MEGA')
%         MRS_opt.editTp3     = editTp3;               % duration of 2nd editing pulse [ms]
%         MRS_opt.editTp4     = editTp4;               % duration of 2nd editing pulse [ms]
%     end
% end



% THIS GETS OVERWRITTEN ANYWAY
% %Calculate new delays by subtracting the pulse durations from the taus
% %vector;
% taus           = [TE1/2];               %middle 2nd EDITING to the start of readout
% %taus                = tausA;
% delays         = zeros(size(taus));
% delays(1)      = taus(1)-(refocDuration/2);
% delays(2)      = 0; %taus(2)-((refocDuration+editTp)/2);
% delays(3)      = 0; %taus(3)-((editTp+refocDuration)/2);
% delays(4)      = 0; %taus(4)-((refocDuration+editTp)/2);
% delays(5)      = 0; %taus(5)-(editTp/2);
% 
% MRS_opt.taus   = taus;
% MRS_opt.delays = delays;


%Creating propagators for editing pulse
% if ~strcmp(MRS_opt.seq, 'UnEdited')
%     [MRS_opt.QoutONA]  = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRFonA,MRS_opt.editTp,MRS_opt.edit_flipAngle,0);
%     [MRS_opt.QoutONB]  = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRFonB,MRS_opt.editTp,MRS_opt.edit_flipAngle,0);
%     if ~strcmp(MRS_opt.seq, 'MEGA')
%         [MRS_opt.QoutONC]  = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRFonC,MRS_opt.editTp,MRS_opt.edit_flipAngle,0);
%         [MRS_opt.QoutOND]  = calc_shapedRF_propagator_edit(MRS_opt.H,MRS_opt.editRFonD,MRS_opt.editTp,MRS_opt.edit_flipAngle,0);
%     end
% end


