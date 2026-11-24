function MRS_opt = computeTimings(MRS_opt)
% COMPUTETIMINGS Pulse-to-pulse timings and free-evolution delays.
%
%   MRS_opt = computeTimings(MRS_opt) works out
%       MRS_opt.taus   time between the phase centres of successive pulses
%                      (and from the last pulse to the start of readout), ms
%       MRS_opt.delays free-evolution delays between the end of one pulse and
%                      the start of the next, ms (taus minus half-durations)
%       MRS_opt.subTEs [TE1 TE2] sub-echo times, ms
%   from the sequence definition. If MRS_opt.pulseTimings (phase centres of
%   the pulses) is given it is used directly; otherwise the timings are
%   derived from MRS_opt.TE1 (or TM for STEAM), which for some sequences
%   means assuming a standard pulse layout.
%
%   Errors out if the delays do not add up to the echo time or if a pulse
%   does not fit into its interval (negative delay).
%
%   See also setupSequences.

seq             = MRS_opt.seq;
localization    = MRS_opt.localization;
implementation  = MRS_opt.implementation;
TE              = MRS_opt.TE;
if isfield(MRS_opt, 'TM')
    TM          = MRS_opt.TM;              % Mixing time (only for STEAM)
end
refocDuration   = MRS_opt.refocDuration;
if find(strcmpi(MRS_opt.seq, ["MEGA", "HERMES", "HERCULES"]))
    editDurations   = MRS_opt.editDurations;
end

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
end
