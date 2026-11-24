function MRS_opt = parseSimOptions(MRS_opt, simOpts)
% PARSESIMOPTIONS Add the simulation options (JSON) to MRS_opt.
%
%   MRS_opt = parseSimOptions(MRS_opt, simOpts) copies the fields of the
%   structure read from a simoptions/*.json file into MRS_opt: carrier
%   frequency, number of samples, spectral width, line broadening, output
%   file name, and the spatial grid (number of points nX/nY/nZ, nominal voxel
%   thickness thkX/thkY/thkZ in cm and field of view fovX/fovY/fovZ in cm). A
%   single value for the grid parameters means an isotropic simulation.
%
%   See also run_simulations_cloud, parseSequenceDefinition.

MRS_opt.centreFreq     = simOpts.centreFreq;        % Slice-selective carrier frequency ("delta frequency")
MRS_opt.Npts           = simOpts.samples;           % Number of time-domain samples in the signal
MRS_opt.sw             = simOpts.spectralWidth;     % Spectral width in Hz
MRS_opt.lw             = simOpts.lineBroadening;    % Exponential linebroadening applied to the data (in Hz)
MRS_opt.outputFile     = simOpts.outputFile;

% Number of spatial points in all directions [x, y, z]
n = expandToXYZ(simOpts.spatialPoints);
[MRS_opt.nX, MRS_opt.nY, MRS_opt.nZ] = deal(n(1), n(2), n(3));
% Nominal voxel dimensions in cm (determines which points of the grid will be averaged)
thk = expandToXYZ(simOpts.voxelDimensions);
[MRS_opt.thkX, MRS_opt.thkY, MRS_opt.thkZ] = deal(thk(1), thk(2), thk(3));
% Field of view in cm (i.e., spatial range of the grid)
fov = expandToXYZ(simOpts.fieldOfView);
[MRS_opt.fovX, MRS_opt.fovY, MRS_opt.fovZ] = deal(fov(1), fov(2), fov(3));
end

function v = expandToXYZ(v)
% A single value is used for all three directions.
if isscalar(v)
    v = [v v v];
end
end
