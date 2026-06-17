function MRS_opt = setupSequences(MRS_opt)

% Constants
gamma           = 42577000; % gyromagnetic ratio (1H = 42.58 MHz/T)
MRS_opt.gamma   = gamma;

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
implementation  = MRS_opt.implementation;  % Options: JHU/JHU-Universal/Stock/Utrecht/WIP/...
TE              = MRS_opt.TE;              % Echo time
if isfield(MRS_opt, 'TM')
    TM          = MRS_opt.TM;              % Mixing time (only for STEAM)
end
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
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        % refocDuration     = 6.89;
        refRF.tbw = 1.354*refocDuration; %BW50 (kHz) * dur (ms)%1.354
        refRF=rf_resample(refRF,100);
    case {'orig_refoc_mao_100_4.pta', 'orig_refoc_mao_400_4.pta', 'hypsec_500_25600.pta'}
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 4.4;
        %refRF.tbw = 1.31*refocDuration;  %BW50 (kHz) * dur (ms)
    case 'GE_rfa_3.9ms.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 5.2;
        %refRF.tbw = 1.11*refocDuration;  %BW50 (kHz) * dur (ms)
        refRF=rf_resample(refRF,100);
    case 'univ_eddenrefo.pta'
        refRF     = io_loadRFwaveform(refocWaveform,'ref', 0, 0);
        %refocDuration     = 7.0;
        %refRF.tbw = 1.342*refocDuration; %BW50 (kHz) * dur (ms)
    case 'Philips_GOIA_WURST_100pts.mat'
        load Philips_GOIA_WURST_100pts.mat;
        refRF           = Sweep2;
        refRF.tw1       = 4; % increase to w1max = 1 kHz per conversation with Jamie
    case 'GE_GOIA_WURST'
        load GE_GOIA_WURST_100pts.mat;
        refRF      = Sweep_GE_100;
%         refocDuration      = 4.5; % (ms)
%         BW         = 10; % (kHz)
%         refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
%         refRF.f0   = 0;
%         refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
          refRF.tw1  = 2.8739;
          refRF.tthk =  MRS_opt.thkX*(refocDuration/1000);
    case 'FOCI.nmrw'
        refRF      = io_loadRFwaveform(refocWaveform,'ref', 0);
    case 'orig_spredrex.pta'
        % For STEAM
        refRF      = io_loadRFwaveform(refocWaveform,'exc', 0, 0.85);
    case 'GE_WURST_GOIA.txt'
        refRF = io_loadRFwaveform(refocWaveform, 'inv', 0, 0);
%         refocDuration      = 4.5; % (ms)
%         BW         = 10; % (kHz)
%         refRF.tbw  = refocDuration*BW; % dur (ms) * BW50 (kHz)
%         refRF.f0   = 0;
%         refRF.tthk = MRS_opt.thkX*(refocDuration/1000); %This is the time x sliceThickness product for gradient modulated pulses.  It is in units [cm.s]
          refRF.tw1  = 25;
          refRF.tthk =  MRS_opt.thkX*(refocDuration/1000);
    otherwise
        if contains(refocWaveform, 'HSn')
            % Calculate dynamically - To Do: introduce N and R parameters
            [amp, pm]  = calc_hsn(refocDuration, 100, 1, 20);
            refRF.waveform(:,1) = pm;
            refRF.waveform(:,2) = amp;
            refRF.waveform(:,3) = ones(size(pm));
            refRF.type      = 'ref';
            refRF.isGM      = 0;
            refRF.tbw       = 20;
            refRF.tw1       = 12.4141;
        else
            error("Refocusing waveform %s not recognized! Check json", refocWaveform)
        end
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
                    case {'PRESS', 'STEAM'}
                        delays(1)=taus(1)-refocDuration/2;
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=taus(3)-refocDuration/2;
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

                        % calculate total pulse duration for debugging
                        totalPulseDuration = 4*refocDuration + 2*maxEditDuration;
                        
                        switch implementation
                            case 'JHU'
                                % For now, assuming the order:
                                % refoc-edit-refoc-refoc-refoc-edit-readout
                                delays(1)=taus(1)-(refocDuration/2);
                                delays(2)=taus(2)-((refocDuration+maxEditDuration)/2);
                                delays(3)=taus(3)-((maxEditDuration+refocDuration)/2);
                                delays(4)=taus(4)-((refocDuration+refocDuration)/2);
                                delays(5)=taus(5)-((refocDuration+refocDuration)/2);
                                delays(6)=taus(6)-((refocDuration+maxEditDuration)/2);
                                delays(7)=taus(7)-(maxEditDuration/2);
                            case 'CMRR'
                                % eja_svs_mslaser:
                                % edit-refoc-refoc-refoc-edit-refoc-readout
                                delays(1)=taus(1)-(maxEditDuration/2);
                                delays(2)=taus(2)-((refocDuration+maxEditDuration)/2);
                                delays(3)=taus(3)-((refocDuration+refocDuration)/2);
                                delays(4)=taus(4)-((refocDuration+refocDuration)/2);
                                delays(5)=taus(5)-((refocDuration+maxEditDuration)/2);
                                delays(6)=taus(6)-((maxEditDuration+refocDuration)/2);
                                delays(7)=taus(7)-(refocDuration/2);
                        end

                end
                
                
        end
        
        % Sanity check
        assert(TE - sum(delays) - totalPulseDuration < TE*1e-6, 'sum of total pulse durations and total delays (%d ms) does not agree with specified echo time (%d ms)!', sum(delays) + totalPulseDuration, TE);
        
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
                        delays(3)=taus(3)-refocDuration/2;
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 2*refocDuration;

                        % Sanity check
                        assert(TE - sum(delays) - totalPulseDuration < TE*1e-6, 'sum of total pulse durations and total delays (%d ms) does not agree with specified echo time (%d ms)!', sum(delays) + totalPulseDuration, TE);

                    case 'sLASER'
                        % Don't know any better for now than to guess here
                        tau1=(TE/4)/2;
                        tau2=TE/4;
                        tau3=TE/4;
                        tau4=TE/4;
                        tau5=(TE/4)/2;
                        taus = [tau1,tau2,tau3,tau4,tau5];
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 4*refocDuration;

                        delays=zeros(size(taus));
                        delays(1)=taus(1)-(refocDuration/2);
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=taus(3)-refocDuration;
                        delays(4)=taus(4)-refocDuration;
                        delays(5)=taus(5)-(refocDuration/2);

                        % Sanity check
                        assert(TE - sum(delays) - totalPulseDuration < TE*1e-6, 'sum of total pulse durations and total delays (%d ms) does not agree with specified echo time (%d ms)!', sum(delays) + totalPulseDuration, TE);

                    case 'STEAM'
                        % In a previous version of the code, 'taus' was
                        % defined as the set of sub-echo times for PRESS.
                        % It should *always* be the set of time difference between
                        % phase centers of successive pulses instead.
                        taus = [TE/2 TM TE/2];
                        delays(1)=taus(1)-refocDuration/2;
                        delays(2)=taus(2)-refocDuration;
                        delays(3)=taus(3)-refocDuration/2;
                        % calculate total pulse duration for debugging
                        totalPulseDuration = 2*refocDuration;

                        % Sanity check
                        assert((TE+TM) - sum(delays) - totalPulseDuration < (TE+TM)*1e-6, 'sum of total pulse durations and total delays (%d ms) does not agree with sum of specified echo time (%d ms) and mixing time (%d ms)!', sum(delays) + totalPulseDuration, TE, TM);


                end



                if sum(delays<0)
                    error(['ERROR! The following taus are too short: ' num2str(find(delays<0)) '.']);
                end
%                 if taus(1)<refocDuration
%                     error('ERROR:  Echo-time 1 cannot be less than duration of refocusing pulse! ABORTING!!');
%                 end
%                 if taus(2)<refocDuration
%                     error('ERROR:  Echo-time 2 cannot be less than duration of refocusing pulse! ABORTING!!');
%                 end
                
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
                
                % calculate total pulse duration for debugging
                totalPulseDuration = 2*refocDuration + 2*maxEditDuration;

                 % Sanity check
                assert(TE - sum(delays) - totalPulseDuration < TE*1e-6, 'sum of total pulse durations and total delays (%d ms) does not agree with specified echo time (%d ms)!', sum(delays) + totalPulseDuration, TE);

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