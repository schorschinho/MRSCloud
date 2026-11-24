function fids = collectSimulatedFids(saveDir)
% COLLECTSIMULATEDFIDS Gather the simulated FIDs of every metabolite.
%
%   fids = collectSimulatedFids(saveDir) loads the per-metabolite .mat
%   files written by sim_signals (everything in saveDir except the BASIS_*
%   files) and returns a struct with one field per metabolite. Each field
%   holds a struct with the time-domain data of the sub-spectra outA..outD
%   (those that exist).

files = dir(fullfile(saveDir, '*.mat'));
files = files(~startsWith({files.name}, 'BASIS_'));
fids = struct();
for ii = 1:numel(files)
    S = load(fullfile(files(ii).folder, files(ii).name));
    [~, base] = fileparts(files(ii).name);
    metab = matlab.lang.makeValidName(base(find(base == '_', 1, 'last') + 1:end));
    entry = struct();
    for f = fieldnames(S)'
        if startsWith(f{1}, 'out') && isstruct(S.(f{1})) && isfield(S.(f{1}), 'fids')
            entry.(f{1}) = S.(f{1}).fids;
        end
    end
    fids.(metab) = entry;
end
end
