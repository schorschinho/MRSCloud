function MRS_opt = buildSpatialGrid(MRS_opt)
% BUILDSPATIALGRID Positions (in cm) of the spatial simulation grid.
%
%   MRS_opt = buildSpatialGrid(MRS_opt) fills MRS_opt.x, .y and .z with
%   nX/nY/nZ equally spaced positions across the field of view fovX/fovY/fovZ
%   (cm). A direction with a single point is simulated at position 0.
%
%   See also setupSequences.

if MRS_opt.nX>1
    MRS_opt.x       = linspace(-MRS_opt.fovX/2,MRS_opt.fovX/2,MRS_opt.nX); %positions to simulate [cm]
else
    MRS_opt.x=0;
end
if MRS_opt.nY>1
    MRS_opt.y       = linspace(-MRS_opt.fovY/2,MRS_opt.fovY/2,MRS_opt.nY); %positions to simulate [cm]
else
    MRS_opt.y=0;
end
if MRS_opt.nZ>1
    MRS_opt.z       = linspace(-MRS_opt.fovZ/2,MRS_opt.fovZ/2,MRS_opt.nZ); %positions to simulate [cm]
else
    MRS_opt.z=0;
end
end
