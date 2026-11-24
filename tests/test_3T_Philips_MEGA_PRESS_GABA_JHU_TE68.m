% 3T_Philips_MEGA-PRESS-GABA_JHU_TE68 test

% Add MRSCloud path
addpath(genpath(fullfile(userpath, 'mrscloud')));
homePath = strrep(userpath, fullfile('Documents', 'MATLAB'), '');
if ispc
    oneDriveFolder = fullfile(homePath, 'OneDrive - Johns Hopkins');
elseif ismac
    oneDriveFolder = fullfile(homePath, 'Library', 'CloudStorage', 'OneDrive-JohnsHopkins');
end

% Point to sequence definition file
sequenceDefinition = fullfile(userpath, 'mrscloud', 'seqdef', '3T_Philips_MEGA-PRESS-GABA_JHU_TE68.json');
% Point to simulation options file
simOptions = fullfile(userpath, 'mrscloud', 'simoptions', 'default_3-3-3-cm_41-41-41-pts_8192-dpts_4000-hz.json');
% Point to set of metabolites
metabSet = fullfile(userpath, 'mrscloud', 'simoptions', 'metabsets', 'Cr-CrCH2-H2O-NAA.json');

% Write to a temporary folder (run_simulations_cloud wipes its output folder)
save_dir = fullfile(tempdir, 'mrscloud_manual_test');
basis = run_simulations_cloud(save_dir, sequenceDefinition, simOptions, metabSet);
