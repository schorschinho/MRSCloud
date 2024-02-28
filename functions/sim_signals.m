function [MRS_opt,outA,outB,outC,outD] = sim_signals(MRS_opt)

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
splitGroups    = MRS_opt.splitGroups;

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
fprintf('Simulating %s: Ideal excitation along x direction. \n', metab);
% Then we apply the coherence pathway filter for the first time
cohPWIdx = 1;
d = sim_apply_pfilter(d, H, cohPWOrder(cohPWIdx));
fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;
% Then we let the first delay pass until the first refocusing pulse
% starts
d = sim_evolve(d, H, delays(1)/1000);
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(1));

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
        fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
        parfor X=1:length(x_pos)
            % for X=1:length(x_pos)
            d_temp      = apply_propagator_refoc(d, H, whichQRefoc{X});  %Refocusing in the X-direction
            d_temp2{X}  = d_temp;
        end
        % Calculate average density matrix
        d_A=struct([]);
        for X=1:length(x_pos)
            d_A = sim_dAdd(d_A,d_temp2{X});
        end
        % Filter the desired pathway (+1 after the 180 for PRESS; 0 after the 90 for STEAM)
        d_A = sim_apply_pfilter(d_A, H, cohPWOrder(cohPWIdx));
        fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, cohPWOrder(cohPWIdx));
        cohPWIdx = cohPWIdx + 1;

    case 'sLASER'
        % For sLASER, we have a pair of refocusing pulses.
        % Note that the second refocusing pulse in this pair is
        % preceded by the editing pulse, so if this is an editing
        % sequence, we will build the entire ref-edit-ref block
        % into the next section instead for now.
        switch seq
            case 'UnEdited'

                filt1 = cohPWOrder(cohPWIdx);
                cohPWIdx = cohPWIdx + 1;
                filt2 = cohPWOrder(cohPWIdx);
                cohPWIdx = cohPWIdx + 1;
                fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
                fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, filt1);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(2));
                fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
                fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, filt2);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(3));
                parfor X=1:length(x_pos)
                    % for X=1:length(x_pos)
                    % First 180
                    d_temp     = apply_propagator_refoc(d, H, Qrefoc{X});
                    % Coherence pathway filter (+1)
                    d_temp     = sim_apply_pfilter(d_temp, H, filt1);
                    % Let second delay pass
                    d_temp     = sim_evolve(d_temp, H, delays(2)/1000);
                    % Second 180
                    d_temp     = apply_propagator_refoc(d_temp, H, Qrefoc{X});
                    % Coherence pathway filter (-1)
                    d_temp     = sim_apply_pfilter(d_temp, H, filt2);
                    % Let third delay pass
                    d_temp     = sim_evolve(d_temp, H, delays(3)/1000);
                    d_temp2{X}  = d_temp;
                end
            case {'MEGA','HERMES','HERCULES'}
                % Nothing happens
        end

        if ~(strcmpi(localization, 'sLASER') && any(strcmpi(seq, {'MEGA','HERMES','HERCULES'})))
            % Calculate average density matrix
            d_A=struct([]);
            for X=1:length(x_pos)
                d_A        = sim_dAdd(d_A,d_temp2{X});
            end
        end

end


% 3. FIRST EDITING
% Obviously only important for edited sequences
switch seq
    case 'UnEdited'
        switch localization
            case 'PRESS'
                % Nothing happening here. Let the second (PRESS) delay pass.
                d_A = sim_evolve(d_A, H, delays(2)/1000);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(2));
            case 'sLASER'
                % Nothing happening here.
        end
        
    case {'MEGA','HERMES','HERCULES'}
        switch localization
            case 'PRESS'
                if any(strcmp(seq, {'HERMES','HERCULES'}))
                    [cohPWIdx,d_A,d_B,d_C,d_D]   = sim_megapress_shaped_ultrafast_edit1(seq, d_A, H, delays, Qedit, metab,cohPWOrder,cohPWIdx);
                elseif strcmp(seq, 'MEGA')
                    [cohPWIdx,d_A,d_B,~,~]       = sim_megapress_shaped_ultrafast_edit1(seq, d_A, H, delays, Qedit, metab,cohPWOrder,cohPWIdx);
                end
            case 'sLASER'
                if any(strcmp(seq, {'HERMES','HERCULES'}))
                    [cohPWIdx,d_A,d_B,d_C,d_D]   = sim_megaslaser_shaped_ultrafast_edit1(seq, d, H, delays, Qrefoc, Qedit, metab, x_pos,cohPWOrder,cohPWIdx);
                elseif strcmp(seq, 'MEGA')
                    [cohPWIdx,d_A,d_B,~,~]       = sim_megaslaser_shaped_ultrafast_edit1(seq, d, H, delays, Qrefoc, Qedit, metab, x_pos,cohPWOrder,cohPWIdx);
                end
        end
        
end

% 4. SECOND REFOCUSING
% Initialize structure
switch seq
    case 'UnEdited'
        outA = struct([]);
        outA_temp = cell(length(y_pos));
    case 'MEGA'
        outA = struct([]);
        outB = struct([]);
        outA_temp = cell(length(y_pos));
        outB_temp = cell(length(y_pos));
    case {'HERMES', 'HERCULES'}
        outA = struct([]);
        outB = struct([]);
        outC = struct([]);
        outD = struct([]);
        outA_temp = cell(length(y_pos));
        outB_temp = cell(length(y_pos));
        outC_temp = cell(length(y_pos));
        outD_temp = cell(length(y_pos));
end

switch seq
    case 'UnEdited'
        switch localization
            case {'PRESS', 'STEAM'}
                fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
                parfor Y=1:length(y_pos)
                    % for Y=1:length(y_pos)
                    d_A_temp      = apply_propagator_refoc(d_A, H, Qrefoc{Y});  %Refocusing in the X-direction
                    outA_temp{Y}  = d_A_temp;
                end %end of spatial loop (parfor) in y direction.
                
            case 'sLASER'
                % For sLASER, we have a pair of refocusing pulses
                filt3 = cohPWOrder(cohPWIdx);
                cohPWIdx = cohPWIdx + 1;
                filt4 = cohPWOrder(cohPWIdx);
                cohPWIdx = cohPWIdx + 1;
                fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
                fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, filt3);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(4));
                fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
                fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, filt4);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(5));
                parfor Y=1:length(y_pos)
                    % for X=1:length(x_pos)
                    % First 180
                    d_A_temp     = apply_propagator_refoc(d_A, H, Qrefoc{Y});
                    % Coherence pathway filter (+1)
                    d_A_temp     = sim_apply_pfilter(d_A_temp, H, filt3);
                    % Let fourth delay pass
                    d_A_temp     = sim_evolve(d_A_temp, H, delays(4)/1000);
                    % Second 180
                    d_A_temp     = apply_propagator_refoc(d_A_temp, H, Qrefoc{Y});
                    % Coherence pathway filter (+1)
                    d_A_temp     = sim_apply_pfilter(d_A_temp, H, filt4);
                    % Let fifth delay pass
                    d_A_temp=sim_evolve(d_A_temp, H, delays(5)/1000);
                    outA_temp{Y}  = d_A_temp;
                end
        end
        
    case {'MEGA','HERMES','HERCULES'}
        switch localization
            case 'PRESS'
       
                if strcmp(seq, 'MEGA')
                    parfor Y=1:length(y_pos)
                        [outA_temp{Y},outB_temp{Y},~,~]                       = sim_megapress_shaped_ultrafast_Ref2(seq,H,Qrefoc{Y},metab,d_A,d_B);
                    end
                elseif any(strcmp(seq, {'HERMES','HERCULES'}))
                    parfor Y=1:length(y_pos)
                        [outA_temp{Y},outB_temp{Y},outC_temp{Y},outD_temp{Y}] = sim_megapress_shaped_ultrafast_Ref2(seq,H,Qrefoc{Y},metab,d_A,d_B,d_C,d_D);
                    end
                end %end of spatial loop (parfor) in y direction.
                
            case 'sLASER'
                parfor Y=1:length(y_pos)
                    if any(strcmp(seq, {'HERMES','HERCULES'}))
                        [outA_temp{Y},outB_temp{Y},outC_temp{Y},outD_temp{Y}] = sim_megaslaser_shaped_ultrafast_Ref2(seq,H,Qrefoc{Y},metab,delays,cohPWOrder,cohPWIdx,d_A,d_B,d_C,d_D);
                    elseif strcmp(seq, 'MEGA')
                        [outA_temp{Y},outB_temp{Y},~,~]                       = sim_megaslaser_shaped_ultrafast_Ref2(seq,H,Qrefoc{Y},metab,delays,cohPWOrder,cohPWIdx,d_A,d_B);
                    end %end of spatial loop (parfor) in y direction.
                end
        end
end

%Now combine the outputs;  Again, doing this inside a separate for loop
%becuase I can't figure out how to do this inside the parfor loop:
switch seq
    case 'UnEdited'
        d_Ay=struct([]);
    case 'MEGA'
        d_Ay=struct([]);
        d_By=struct([]);
    case {'HERMES', 'HERCULES'}
        d_Ay=struct([]);
        d_By=struct([]);
        d_Cy=struct([]);
        d_Dy=struct([]);
end

for Y=1:length(y_pos)
    switch seq
        case 'UnEdited'
            d_Ay         =sim_dAdd(d_Ay,outA_temp{Y}); % scnh
        case 'MEGA'
            d_Ay         =sim_dAdd(d_Ay,outA_temp{Y});
            d_By         =sim_dAdd(d_By,outB_temp{Y});
        case {'HERMES', 'HERCULES'}
            d_Ay         =sim_dAdd(d_Ay,outA_temp{Y});
            d_By         =sim_dAdd(d_By,outB_temp{Y});
            d_Cy         =sim_dAdd(d_Cy,outC_temp{Y});
            d_Dy         =sim_dAdd(d_Dy,outD_temp{Y});
    end
end

% 5. SECOND EDITING AND READOUT
% pfilter-delay-edit-delay-readout
switch seq
    case 'UnEdited'
        % Let third (PRESS) delay pass
        switch localization
            case {'PRESS', 'STEAM'}
                d_Ay=sim_evolve(d_Ay, H, delays(3)/1000);
                fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(3));
            case 'sLASER'
                % Nothing happens
        end
        
        % Read out the signal
        [outA]                  = sim_readout(d_Ay, H, Npts, sw, lw, 90, 'L', splitGroups); %Readout along y (90 degree phase);
        fprintf('Simulating %s: Readout. \n', metab);
        % Shift ppm axis a little
        ppm_old                 = outA.ppm;
        outA.ppm                = ppm_old -((4.65-4.68) + 4.68 -centreFreq); % sim_readout used 4.65, override ppm scale from 4.65 to 3.0, % scnh

%       THIS BELOW IS HOW IT SHOULD BE DONE TO ENSURE THAT PPM AXIS IS CORRECT AND CENTERED ON 4.68 PPM %        
%         % Shift ppm axis by centreFreq
%         outA = op_freqshift(outA, (4.65-centreFreq)*outA.txfrq*1e-6);
%         % Shift f0 from 4.65 to 4.68
%         outA = op_movef0(outA, 0.03*outA.txfrq*1e-6);
%       THIS ABOVE IS HOW IT SHOULD BE DONE TO ENSURE THAT PPM AXIS IS CORRECT AND CENTERED ON 4.68 PPM %    

    case {'MEGA','HERMES','HERCULES'}
        switch localization
            case 'PRESS'
                if any(strcmp(seq, {'HERMES','HERCULES'}))
                    [cohPWIdx,outA,outB,outC,outD]   = sim_megapress_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,seq,taus,metab,cohPWOrder,cohPWIdx,d_Ay,d_By,d_Cy,d_Dy);
                elseif strcmp(seq, 'MEGA')
                    [cohPWIdx,outA,outB,~,~]         = sim_megapress_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,seq,taus,metab,cohPWOrder,cohPWIdx,d_Ay,d_By);
                end
            case 'sLASER'
                if any(strcmp(seq, {'HERMES','HERCULES'}))
                    [cohPWIdx,outA,outB,outC,outD]   = sim_megaslaser_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,seq,taus,metab,d_Ay,d_By,d_Cy,d_Dy);
                elseif strcmp(seq, 'MEGA')
                    [cohPWIdx,outA,outB,~,~]         = sim_megaslaser_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,seq,taus,metab,d_Ay,d_By);
                end
        end
        
end


fprintf('done!\n');




%For consistent scaling across different shaped simulations, we need to :
%1.  Scale down by the total number of simulations run (since these were
%    all added together.
numSims=(nX*nY);
switch seq
    case 'UnEdited'
        outA=op_ampScale(outA,1/numSims);
    case 'MEGA'
        outA=op_ampScale(outA,1/numSims);
        outB=op_ampScale(outB,1/numSims);
    case {'HERMES', 'HERCULES'}
        outA=op_ampScale(outA,1/numSims);
        outB=op_ampScale(outB,1/numSims);
        outC=op_ampScale(outC,1/numSims);
        outD=op_ampScale(outD,1/numSims);
end

%2.  Scale by the total size of the simulated region, relative to the size
%    of the voxel.
if fovX>thkX
    voxRatio=(thkX*thkY)/(fovX*fovY);
else
    voxRatio=1;
end

switch seq
    case 'UnEdited'
        outA=op_ampScale(outA,1/voxRatio);
    case 'MEGA'
        outA=op_ampScale(outA,1/voxRatio);
        outB=op_ampScale(outB,1/voxRatio);
    case {'HERMES', 'HERCULES'}
        outA=op_ampScale(outA,1/voxRatio);
        outB=op_ampScale(outB,1/voxRatio);
        outC=op_ampScale(outC,1/voxRatio);
        outD=op_ampScale(outD,1/voxRatio);
end
% 
% % Correct residual DC offset
% switch seq
%     case 'UnEdited'
%         outA = op_dccorr_FID_A(outA,'p');
%     case 'MEGA'
%         outA = op_dccorr_FID_A(outA,'p');
%         outB = op_dccorr_FID_A(outB,'p');
%     case {'HERMES', 'HERCULES'}
%         outA = op_dccorr_FID_A(outA,'p');
%         outB = op_dccorr_FID_A(outB,'p');
%         outC = op_dccorr_FID_A(outC,'p');
%         outD = op_dccorr_FID_A(outD,'p');
% end

% Write metabolite name tags into the output
metName = determineMetNameString(splitGroups, metab, MRS_opt);
switch seq
    case 'UnEdited'
        outA.name=metName;
        %save(out_name,'outA');
        save(fullfile(save_dir,out_name),'outA');
    case 'MEGA'
        outA.name=metName;
        outB.name=metName;
        %save(out_name,'outA','outB');
        save(fullfile(save_dir,out_name),'outA','outB');
    case {'HERMES', 'HERCULES'}
        outA.name=metName;
        outB.name=metName;
        outC.name=metName;
        outD.name=metName;
        %save(out_name,'outA','outB','outC','outD');
        save(fullfile(save_dir,out_name),'outA','outB','outC','outD');
end

end

% Nested Function #1, determine whether the metabolite name tag stored
% within the outputs is the whole metabolite (in case the groups are not
% split) or the moiety name (in case the groups are split)
function metName = determineMetNameString(splitGroups, metab, MRS_opt)

% Are the groups split?
if splitGroups % yes

    % assemble a cell
    nGroups = length(MRS_opt.sys);
    for rr = 1:nGroups
        metName{rr} = MRS_opt.sys(rr).name;
    end

else % no
    metName = metab;
end

end

%
% %Nested Function #1, create a dual-lobe pulse with a fixed 20 ms pulse
% function [dl_struct] = dual_lobe_split_fn(sl_struct, dl_split, tw1)
% %Load sl editing RF waveform
% SG_sl               = sl_struct;
% SG_sl_dur           = 20; %ms - duration of the editing pulse
% time2               = 1:200; %200 points
% time2               = time2/200*SG_sl_dur/1000;
% %CALCULATE THE SPLITTING
% split               = dl_split;
% COSCOS              = 2*cos((time2-0.01005)*pi*split);
% %Add the COS modulation
% SG_dl               = SG_sl;
% SG_dl.waveform(:,2) = SG_sl.waveform(:,2).*COSCOS.';
% SG_dl.tw1           = tw1;
% dl_struct           = SG_dl;
% end

%Nested Function #2
function [cohPWIdx, d1,d2,d3,d4] = sim_megapress_shaped_ultrafast_edit1(seq, d_A, H, delays, Qedit, metab, cohPWOrder, cohPWIdx)
                
% This is the second phase of MEGA-PRESS (immediately after the first
% refocusing pulse)
% First, evolve by the second delay
d_A       = sim_evolve(d_A, H, delays(2)/1000);
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(2));

% Now, we're splitting up the density matrix: one for each editing
% sub-experiment:
d_out1  = apply_propagator_edit(d_A, H, Qedit{1});
d_out2  = apply_propagator_edit(d_A, H, Qedit{2});
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3  = apply_propagator_edit(d_A, H, Qedit{3});
    d_out4  = apply_propagator_edit(d_A, H, Qedit{4});
end
fprintf('Simulating %s: Applying editing pulse. \n', metab);

% Apply the coherence pathway filter
d1      = sim_apply_pfilter(d_out1, H, cohPWOrder(cohPWIdx));
d2      = sim_apply_pfilter(d_out2, H, cohPWOrder(cohPWIdx));
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d3      = sim_apply_pfilter(d_out3, H, cohPWOrder(cohPWIdx));        %Apply pfilter
    d4      = sim_apply_pfilter(d_out4, H, cohPWOrder(cohPWIdx));        %Apply pfilter
end
fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Evolve
d1      = sim_evolve(d1, H, delays(3)/1000);                             %Evolve by delays(3)
d2      = sim_evolve(d2, H, delays(3)/1000);                             %Evolve by delays(3)
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d3      = sim_evolve(d3, H, delays(3)/1000);                             %Evolve by delays(3)
    d4      = sim_evolve(d4, H, delays(3)/1000);                             %Evolve by delays(3)
elseif strcmp(seq, 'MEGA')
    d3      = 0;
    d4      = 0;
end
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(3));

%SEND IT TO THE NEXT DIRECTION**************
end

%Nested Function #3
function [d_out1,d_out2,d_out3,d_out4] = sim_megapress_shaped_ultrafast_Ref2(seq,H,Qrefoc,metab,d1,d2,d3,d4)

%CONTINUE PULSE SEQUENCE************
d_out1   = apply_propagator_refoc(d1, H, Qrefoc);
d_out2   = apply_propagator_refoc(d2, H, Qrefoc);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3   = apply_propagator_refoc(d3, H, Qrefoc);
    d_out4   = apply_propagator_refoc(d4, H, Qrefoc);
elseif strcmp(seq, 'MEGA')
    d_out3   = 0;
    d_out4   = 0;
end
fprintf('Simulating %s: Applying refocusing pulse. \n', metab);

%SEND IT TO THE TAIL OF THE SEQUENCE**************
end

function [cohPWIdx,out1,out2,out3,out4] = sim_megapress_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,splitGroups,seq,taus,metab,cohPWOrder,cohPWIdx,d1,d2,d3,d4)

% This is the final phase of MEGA-PRESS (immediately after the second
% refocusing pulse)
% Apply the coherence pathway filter
d1       = sim_apply_pfilter(d1, H, cohPWOrder(cohPWIdx));
d2       = sim_apply_pfilter(d2, H, cohPWOrder(cohPWIdx));
if ~strcmp(seq, 'MEGA')
    d3       = sim_apply_pfilter(d3, H, cohPWOrder(cohPWIdx));
    d4       = sim_apply_pfilter(d4, H, cohPWOrder(cohPWIdx));
end
fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Let the fourth delay pass (between second refocusing and second editing pulse)
d1       = sim_evolve(d1, H, delays(4)/1000);
d2       = sim_evolve(d2, H, delays(4)/1000);
if ~strcmp(seq, 'MEGA')
    d3       = sim_evolve(d3, H, delays(4)/1000);
    d4       = sim_evolve(d4, H, delays(4)/1000);
end
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(4));

% Apply second editing pulse
d_out1   = apply_propagator_edit(d1, H, Qedit{1});
d_out2   = apply_propagator_edit(d2, H, Qedit{2});
if ~strcmp(seq, 'MEGA')
    d_out3   = apply_propagator_edit(d3, H, Qedit{3});
    d_out4   = apply_propagator_edit(d4, H, Qedit{4});
end
fprintf('Simulating %s: Applying editing pulse. \n', metab);

% Apply the coherence pathway filter
d1       = sim_apply_pfilter(d_out1, H,cohPWOrder(cohPWIdx));
d2       = sim_apply_pfilter(d_out2, H,cohPWOrder(cohPWIdx));
if ~strcmp(seq, 'MEGA')
    d3       = sim_apply_pfilter(d_out3, H, cohPWOrder(cohPWIdx));
    d4       = sim_apply_pfilter(d_out4, H, cohPWOrder(cohPWIdx));
end
fprintf('Simulating %s: Applying coherence pathway filter (%+d). \n', metab, cohPWOrder(cohPWIdx));
cohPWIdx = cohPWIdx + 1;

% Let the last delay pass (between second editing pulse and readout)
d1       = sim_evolve(d1, H, delays(5)/1000);                            %Evolve by delays(5)
d2       = sim_evolve(d2, H, delays(5)/1000);                            %Evolve by delays(5)
if ~strcmp(seq, 'MEGA')
    d3       = sim_evolve(d3, H, delays(5)/1000);                            %Evolve by delays(5)
    d4       = sim_evolve(d4, H, delays(5)/1000);                            %Evolve by delays(5)
end

% Readout
[out1,~] = sim_readout(d1, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
[out2,~] = sim_readout(d2, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
if ~strcmp(seq, 'MEGA')
    [out3,~] = sim_readout(d3, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
    [out4,~] = sim_readout(d4, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
else
    out3     = 0;
    out4     = 0;
end
fprintf('Simulating %s: Readout. \n', metab);
%END PULSE SEQUENCE**************

%Correct the ppm scale:
out1.ppm =out1.ppm-((4.65-4.68) + 4.68-centreFreq);
out2.ppm =out2.ppm-((4.65-4.68) + 4.68-centreFreq);
if ~strcmp(seq, 'MEGA')
    out3.ppm =out3.ppm-((4.65-4.68) + 4.68-centreFreq);
    out4.ppm =out4.ppm-((4.65-4.68) + 4.68-centreFreq);
end
%Fill in structure header fields:
out1.seq=seq;
out1.te=sum(taus);
out1.sim='shaped';

out2.seq=seq;
out2.te=sum(taus);
out2.sim='shaped';

if ~strcmp(seq, 'MEGA')
    out3.seq=seq;
    out3.te=sum(taus);
    out3.sim='shaped';
    
    out4.seq=seq;
    out4.te=sum(taus);
    out4.sim='shaped';
end

%Additional fields for compatibility with FID-A processing tools.
out1.sz=size(out1.specs);
out1.date=date;
out1.dims.t=1;
out1.dims.coils=0;
out1.dims.averages=0;
out1.dims.subSpecs=0;
out1.dims.extras=0;
out1.averages=1;
out1.rawAverages=1;
out1.subspecs=1;
out1.rawSubspecs=1;
out1.flags.writtentostruct=1;
out1.flags.gotparams=1;
out1.flags.leftshifted=0;
out1.flags.filtered=0;
out1.flags.zeropadded=0;
out1.flags.freqcorrected=0;
out1.flags.phasecorrected=0;
out1.flags.averaged=1;
out1.flags.addedrcvrs=1;
out1.flags.subtracted=1;
out1.flags.writtentotext=0;
out1.flags.downsampled=0;
out1.flags.isISIS=0;
out1.seq = char(seq); % scnh

out2.sz=size(out2.specs);
out2.date=date;
out2.dims.t=1;
out2.dims.coils=0;
out2.dims.averages=0;
out2.dims.subSpecs=0;
out2.dims.extras=0;
out2.averages=1;
out2.rawAverages=1;
out2.subspecs=1;
out2.rawSubspecs=1;
out2.flags.writtentostruct=1;
out2.flags.gotparams=1;
out2.flags.leftshifted=0;
out2.flags.filtered=0;
out2.flags.zeropadded=0;
out2.flags.freqcorrected=0;
out2.flags.phasecorrected=0;
out2.flags.averaged=1;
out2.flags.addedrcvrs=1;
out2.flags.subtracted=1;
out2.flags.writtentotext=0;
out2.flags.downsampled=0;
out2.flags.isISIS=0;
out2.seq = char(seq); % scnh

if splitGroups
    out1.dims.extras = 2;
    out2.dims.extras = 2;
end

if ~strcmp(seq, 'MEGA') && ~strcmp(seq, 'UnEdited')
    out3.sz=size(out3.specs);
    out3.date=date;
    out3.dims.t=1;
    out3.dims.coils=0;
    out3.dims.averages=0;
    out3.dims.subSpecs=0;
    out3.dims.extras=0;
    out3.averages=1;
    out3.rawAverages=1;
    out3.subspecs=1;
    out3.rawSubspecs=1;
    out3.flags.writtentostruct=1;
    out3.flags.gotparams=1;
    out3.flags.leftshifted=0;
    out3.flags.filtered=0;
    out3.flags.zeropadded=0;
    out3.flags.freqcorrected=0;
    out3.flags.phasecorrected=0;
    out3.flags.averaged=1;
    out3.flags.addedrcvrs=1;
    out3.flags.subtracted=1;
    out3.flags.writtentotext=0;
    out3.flags.downsampled=0;
    out3.flags.isISIS=0;
    out3.seq = char(seq); % scnh
    
    out4.sz=size(out4.specs);
    out4.date=date;
    out4.dims.t=1;
    out4.dims.coils=0;
    out4.dims.averages=0;
    out4.dims.subSpecs=0;
    out4.dims.extras=0;
    out4.averages=1;
    out4.rawAverages=1;
    out4.subspecs=1;
    out4.rawSubspecs=1;
    out4.flags.writtentostruct=1;
    out4.flags.gotparams=1;
    out4.flags.leftshifted=0;
    out4.flags.filtered=0;
    out4.flags.zeropadded=0;
    out4.flags.freqcorrected=0;
    out4.flags.phasecorrected=0;
    out4.flags.averaged=1;
    out4.flags.addedrcvrs=1;
    out4.flags.subtracted=1;
    out4.flags.writtentotext=0;
    out4.flags.downsampled=0;
    out4.flags.isISIS=0;
    out4.seq = char(seq); % scnh
    
    if splitGroups
        out3.dims.extras = 2;
        out4.dims.extras = 2;
    end

end

end











%Nested Function #2
function [d1,d2,d3,d4] = sim_megaslaser_shaped_ultrafast_edit1(seq, d, H, delays, Qrefoc, Qedit, metab, x_pos,cohPWOrder,cohPWIdx)

% For MEGA-sLASER, we have to start with the first pulse of the refocusing
% pulse pair, followed by the first editing pulse, then the second pulse of
% the refocusing pair. After each pulse, we apply the coherence pathway
% filter.
fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
fprintf('Simulating %s: Applying coherence pathway filter (+1). \n', metab);
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(2));
fprintf('Simulating %s: Applying editing pulse. \n', metab);
fprintf('Simulating %s: Applying coherence pathway filter (+1). \n', metab);
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(3));
fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
fprintf('Simulating %s: Applying coherence pathway filter (-1). \n', metab);
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(4));
parfor X=1:length(x_pos)
    % for X=1:length(x_pos)
    % First 180
    d_temp     = apply_propagator_refoc(d,H,Qrefoc{X});
    % Coherence pathway filter (+1)
    d_temp     = sim_apply_pfilter(d_temp,H,+1);
    % Let second delay pass
    d_temp     = sim_evolve(d_temp, H, delays(2)/1000);
    
    % Now, we're splitting up the density matrix: one for each editing
    % sub-experiment:
    d_tempA  = apply_propagator_edit(d_temp, H, Qedit{1});
    d_tempB  = apply_propagator_edit(d_temp, H, Qedit{2});
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d_tempC  = apply_propagator_edit(d_temp, H, Qedit{3});
        d_tempD  = apply_propagator_edit(d_temp, H, Qedit{4});
    end
    % Apply the coherence pathway filter
    d_tempA      = sim_apply_pfilter(d_tempA, H, +1);
    d_tempB      = sim_apply_pfilter(d_tempB, H, +1);
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d_tempC      = sim_apply_pfilter(d_tempC, H, +1);
        d_tempD      = sim_apply_pfilter(d_tempD, H, +1);
    end
    % Let third delay pass
    d_tempA      = sim_evolve(d_tempA, H, delays(3)/1000);                             %Evolve by delays(3)
    d_tempB      = sim_evolve(d_tempB, H, delays(3)/1000);                             %Evolve by delays(3)
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d_tempC      = sim_evolve(d_tempC, H, delays(3)/1000);                             %Evolve by delays(3)
        d_tempD      = sim_evolve(d_tempD, H, delays(3)/1000);                             %Evolve by delays(3)
    elseif strcmp(seq, 'MEGA')
        d_tempC      = 0;
        d_tempD      = 0;
    end
    
    % Second 180
    d_tempA  = apply_propagator_refoc(d_tempA, H, Qrefoc{X});
    d_tempB  = apply_propagator_refoc(d_tempB, H, Qrefoc{X});
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d_tempC  = apply_propagator_refoc(d_tempC, H, Qrefoc{X});
        d_tempD  = apply_propagator_refoc(d_tempD, H, Qrefoc{X});
    end
    
    % Coherence pathway filter (+1)
    d_tempA      = sim_apply_pfilter(d_tempA, H, -1);
    d_tempB      = sim_apply_pfilter(d_tempB, H, -1);
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d_tempC      = sim_apply_pfilter(d_tempC, H, -1);
        d_tempD      = sim_apply_pfilter(d_tempD, H, -1);
    end
    
    d_tempA_out{X}  = d_tempA;
    d_tempB_out{X}  = d_tempB;
    d_tempC_out{X}  = d_tempC;
    d_tempD_out{X}  = d_tempD;
end

% Calculate average density matrix
d1=struct([]);
d2=struct([]);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d3=struct([]);
    d4=struct([]);
end
for X=1:length(x_pos)
    d1        = sim_dAdd(d1,d_tempA_out{X});
    d2        = sim_dAdd(d2,d_tempB_out{X});
    if any(strcmp(seq, {'HERMES','HERCULES'}))
        d3        = sim_dAdd(d3,d_tempC_out{X});
        d4        = sim_dAdd(d4,d_tempD_out{X});
    end
end

% Let fourth delay (second 180 to next first 180)
d1      = sim_evolve(d1, H, delays(4)/1000); 
d2      = sim_evolve(d2, H, delays(4)/1000); 
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d3      = sim_evolve(d3, H, delays(4)/1000);
    d4      = sim_evolve(d4, H, delays(4)/1000);
elseif strcmp(seq, 'MEGA')
    d3      = 0;
    d4      = 0;
end

%SEND IT TO THE NEXT DIRECTION**************
end

%Nested Function #3
function [d_out1,d_out2,d_out3,d_out4] = sim_megaslaser_shaped_ultrafast_Ref2(seq,H,Qrefoc,metab,delays,cohPWOrder,cohPWIdx,d1,d2,d3,d4)
%CONTINUE PULSE SEQUENCE************
% Play the second pair of refocusing pulses right after one
% another. The second editing pulse comes between the
% second refocusing module and the readout.

% First of the paired refocusing pulses
fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
d_out1   = apply_propagator_refoc(d1, H, Qrefoc);
d_out2   = apply_propagator_refoc(d2, H, Qrefoc);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3   = apply_propagator_refoc(d3, H, Qrefoc);
    d_out4   = apply_propagator_refoc(d4, H, Qrefoc);
end

% Coherence pathway filter (-1)
fprintf('Simulating %s: Applying coherence pathway filter (+1). \n', metab);
d_out1   = sim_apply_pfilter(d_out1, H, +1);
d_out2   = sim_apply_pfilter(d_out2, H, +1);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3   = sim_apply_pfilter(d_out3, H, +1);
    d_out4   = sim_apply_pfilter(d_out4, H, +1);
end

% Let fifth delay (first 180 to second 180) pass
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(5));
d_out1      = sim_evolve(d_out1, H, delays(5)/1000); 
d_out2      = sim_evolve(d_out2, H, delays(5)/1000); 
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3      = sim_evolve(d_out3, H, delays(5)/1000);
    d_out4      = sim_evolve(d_out4, H, delays(5)/1000);
end

% Second of the paired refocusing pulses
fprintf('Simulating %s: Applying refocusing pulse. \n', metab);
d_out1   = apply_propagator_refoc(d_out1, H, Qrefoc);
d_out2   = apply_propagator_refoc(d_out2, H, Qrefoc);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3   = apply_propagator_refoc(d_out3, H, Qrefoc);
    d_out4   = apply_propagator_refoc(d_out4, H, Qrefoc);
end

% Coherence pathway filter (+1)
fprintf('Simulating %s: Applying coherence pathway filter (-1). \n', metab);
d_out1   = sim_apply_pfilter(d_out1, H, -1);
d_out2   = sim_apply_pfilter(d_out2, H, -1);
if any(strcmp(seq, {'HERMES','HERCULES'}))
    d_out3   = sim_apply_pfilter(d_out3, H, -1);
    d_out4   = sim_apply_pfilter(d_out4, H, -1);
end

%SEND IT TO THE TAIL OF THE SEQUENCE**************
end

function [out1,out2,out3,out4] = sim_megaslaser_shaped_ultrafast_readout(H,delays,Qedit,Npts,sw,lw,centreFreq,splitGroups,seq,taus,metab,cohPWOrder,cohPWIdx,d1,d2,d3,d4)

% This is the final phase of MEGA-PRESS (immediately after the second
% refocusing pulse)

% Let the sixth delay pass (between second refocusing and second editing pulse)
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(6));
d1       = sim_evolve(d1, H, delays(6)/1000);
d2       = sim_evolve(d2, H, delays(6)/1000);
if ~strcmp(seq, 'MEGA')
    d3       = sim_evolve(d3, H, delays(6)/1000);
    d4       = sim_evolve(d4, H, delays(6)/1000);
end

% Apply second editing pulse
fprintf('Simulating %s: Applying editing pulse. \n', metab);
d_out1   = apply_propagator_edit(d1, H, Qedit{1});
d_out2   = apply_propagator_edit(d2, H, Qedit{2});
if ~strcmp(seq, 'MEGA')
    d_out3   = apply_propagator_edit(d3, H, Qedit{3});
    d_out4   = apply_propagator_edit(d4, H, Qedit{4});
end

% Apply the coherence pathway filter
fprintf('Simulating %s: Applying coherence pathway filter (-1). \n', metab);
d1       = sim_apply_pfilter(d_out1, H,-1);
d2       = sim_apply_pfilter(d_out2, H,-1);
if ~strcmp(seq, 'MEGA')
    d3       = sim_apply_pfilter(d_out3, H, -1);
    d4       = sim_apply_pfilter(d_out4, H, -1);
end

% Let the last delay pass (between second editing pulse and readout)
fprintf('Simulating %s: Free evolution for %2.5d ms. \n', metab, delays(7));
d1       = sim_evolve(d1, H, delays(7)/1000);
d2       = sim_evolve(d2, H, delays(7)/1000);
if ~strcmp(seq, 'MEGA')
    d3       = sim_evolve(d3, H, delays(7)/1000);
    d4       = sim_evolve(d4, H, delays(7)/1000);
end

% Readout
[out1,~] = sim_readout(d1, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
[out2,~] = sim_readout(d2, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
if ~strcmp(seq, 'MEGA')
    [out3,~] = sim_readout(d3, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
    [out4,~] = sim_readout(d4, H, Npts, sw, lw, 90, 'L', splitGroups);            %Readout along y (90 degree phase);
else
    out3     = 0;
    out4     = 0;
end
fprintf('Simulating %s: Readout. \n', metab);
%END PULSE SEQUENCE**************

%Correct the ppm scale:
out1.ppm =out1.ppm-((4.65-4.68) + 4.68-centreFreq);
out2.ppm =out2.ppm-((4.65-4.68) + 4.68-centreFreq);
if ~strcmp(seq, 'MEGA')
    out3.ppm =out3.ppm-((4.65-4.68) + 4.68-centreFreq);
    out4.ppm =out4.ppm-((4.65-4.68) + 4.68-centreFreq);
end
%Fill in structure header fields:
out1.seq=seq;
out1.te=sum(taus);
out1.sim='shaped';

out2.seq=seq;
out2.te=sum(taus);
out2.sim='shaped';

if ~strcmp(seq, 'MEGA')
    out3.seq=seq;
    out3.te=sum(taus);
    out3.sim='shaped';
    
    out4.seq=seq;
    out4.te=sum(taus);
    out4.sim='shaped';
end

%Additional fields for compatibility with FID-A processing tools.
out1.sz=size(out1.specs);
out1.date=date;
out1.dims.t=1;
out1.dims.coils=0;
out1.dims.averages=0;
out1.dims.subSpecs=0;
out1.dims.extras=0;
out1.averages=1;
out1.rawAverages=1;
out1.subspecs=1;
out1.rawSubspecs=1;
out1.flags.writtentostruct=1;
out1.flags.gotparams=1;
out1.flags.leftshifted=0;
out1.flags.filtered=0;
out1.flags.zeropadded=0;
out1.flags.freqcorrected=0;
out1.flags.phasecorrected=0;
out1.flags.averaged=1;
out1.flags.addedrcvrs=1;
out1.flags.subtracted=1;
out1.flags.writtentotext=0;
out1.flags.downsampled=0;
out1.flags.isISIS=0;
out1.seq = char(seq); % scnh

out2.sz=size(out2.specs);
out2.date=date;
out2.dims.t=1;
out2.dims.coils=0;
out2.dims.averages=0;
out2.dims.subSpecs=0;
out2.dims.extras=0;
out2.averages=1;
out2.rawAverages=1;
out2.subspecs=1;
out2.rawSubspecs=1;
out2.flags.writtentostruct=1;
out2.flags.gotparams=1;
out2.flags.leftshifted=0;
out2.flags.filtered=0;
out2.flags.zeropadded=0;
out2.flags.freqcorrected=0;
out2.flags.phasecorrected=0;
out2.flags.averaged=1;
out2.flags.addedrcvrs=1;
out2.flags.subtracted=1;
out2.flags.writtentotext=0;
out2.flags.downsampled=0;
out2.flags.isISIS=0;
out2.seq = char(seq); % scnh

if splitGroups
    out1.dims.extras = 2;
    out2.dims.extras = 2;
end

if ~strcmp(seq, 'MEGA') && ~strcmp(seq, 'UnEdited')
    out3.sz=size(out3.specs);
    out3.date=date;
    out3.dims.t=1;
    out3.dims.coils=0;
    out3.dims.averages=0;
    out3.dims.subSpecs=0;
    out3.dims.extras=0;
    out3.averages=1;
    out3.rawAverages=1;
    out3.subspecs=1;
    out3.rawSubspecs=1;
    out3.flags.writtentostruct=1;
    out3.flags.gotparams=1;
    out3.flags.leftshifted=0;
    out3.flags.filtered=0;
    out3.flags.zeropadded=0;
    out3.flags.freqcorrected=0;
    out3.flags.phasecorrected=0;
    out3.flags.averaged=1;
    out3.flags.addedrcvrs=1;
    out3.flags.subtracted=1;
    out3.flags.writtentotext=0;
    out3.flags.downsampled=0;
    out3.flags.isISIS=0;
    out3.seq = char(seq); % scnh
    
    out4.sz=size(out4.specs);
    out4.date=date;
    out4.dims.t=1;
    out4.dims.coils=0;
    out4.dims.averages=0;
    out4.dims.subSpecs=0;
    out4.dims.extras=0;
    out4.averages=1;
    out4.rawAverages=1;
    out4.subspecs=1;
    out4.rawSubspecs=1;
    out4.flags.writtentostruct=1;
    out4.flags.gotparams=1;
    out4.flags.leftshifted=0;
    out4.flags.filtered=0;
    out4.flags.zeropadded=0;
    out4.flags.freqcorrected=0;
    out4.flags.phasecorrected=0;
    out4.flags.averaged=1;
    out4.flags.addedrcvrs=1;
    out4.flags.subtracted=1;
    out4.flags.writtentotext=0;
    out4.flags.downsampled=0;
    out4.flags.isISIS=0;
    out4.seq = char(seq); % scnh
   
    if splitGroups
        out3.dims.extras = 2;
        out4.dims.extras = 2;
    end

end

end
