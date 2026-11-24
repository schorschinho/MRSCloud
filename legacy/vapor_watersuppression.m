% VAPOR water suppression block removed from sim_signals.m (it was disabled via
% simulateWS = 0). Kept for reference; it expects the variables d, H, metab,
% centreFreq and MRS_opt from sim_signals, and is not a standalone function.

simulateWS = 0; % don't simulate VAPOR for now

if simulateWS
    if ~strcmp(metab, 'H2O')
        % 0. SIMULATE VAPOR WATER SUPPRESSION
        % (but not for water - we need the water basis function for
        % quantification)
        wsWaveform  = 'P10TR1_500pts.pta';
        wsDur       = 30; % ms according to Will Clarke for 135 Hz
        wsRF        = io_loadRFwaveform(wsWaveform, 'exc', 0);
        wsRF        = rf_freqshift(wsRF, wsDur, (centreFreq-4.68)*MRS_opt.Bo*MRS_opt.gamma/1e6);

        % Nominal flip angle (delays from Deelchand, Across-vendor standardized)
        beta = 110;
        % First VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, beta, 0, 0, 0);
        d           = sim_evolve(d, H, 150);
        % Second VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, beta, 0, 0, 0);
        d           = sim_evolve(d, H, 100);
        % Third VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, 1.78*beta, 0, 0, 0);
        d           = sim_evolve(d, H, 146);
        % Fourth VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, beta, 0, 0, 0);
        d           = sim_evolve(d, H, 105);
        % Fifth VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, 1.78*beta, 0, 0, 0);
        d           = sim_evolve(d, H, 106);
        % Sixth VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, beta, 0, 0, 0);
        d           = sim_evolve(d, H, 68);
        % Seventh VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, 1.78*beta, 0, 0, 0);
        d           = sim_evolve(d, H, 74);
        % Eighth VAPOR
        d           = sim_shapedRF(d, H, wsRF, wsDur, beta, 0, 0, 0);
        d           = sim_evolve(d, H, 18);

        d           = sim_apply_pfilter(d, H, 0);
    end
end
