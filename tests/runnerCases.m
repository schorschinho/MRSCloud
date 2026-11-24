function cases = runnerCases()
% RUNNERCASES Cases for which the full runner output (basis sets) is tested.
%
%   Returns a struct array with fields name (sequence definition), mm
%   (macromolecule definition in mm_library/, or ''), simopts (simulation
%   options file in simoptions/, or '' for the regression default) and file (name of the
%   baseline file in tests/baseline_runner/). The cases cover unedited, MEGA
%   and HERCULES basis sets (1, 4 and 7 LCModel files) and the measured-MM
%   path.

cases = struct( ...
    'name', {'3T_Philips_PRESS_Stock_TE35', ...
             '3T_Philips_MEGA-PRESS-GABA_JHU_TE68', ...
             '3T_Philips_HERCULES-PRESS-GABA-GSH_JHU_TE80', ...
             '7T_Philips_sLASER_Utrecht_TE35'}, ...
    'mm',   {'', '', '', '7T_Philips_sLASER_Utrecht_TE36'}, ...
    'simopts', {'', '', '', 'default_3-3-3-cm_1-1-1-pts_8192-dpts_4000-hz.json'});
for k = 1:numel(cases)
    cases(k).file = [cases(k).name '.mat'];
end
end
