% fit_selectMetabs.m
% Georg Oeltzschner, Johns Hopkins University 2019.
%
% USAGE:
% basisSetOut = fit_selectMetabs(basisSetIn, metabList, fitMM)
% 
% DESCRIPTION:
% This function loads the basis set functions for the metabolites
% that have a positive flag set in the structure metabList, which has
% previously been created with fit_createMetabList.
%
% Only basis functions for the metabolites selected in fit_createMetabList
% will be included. This function will output a modified FID-A basis
% set container, which will be subsequently passed on to the fitting
% algorithm.
%
% The function will also include MM and lipid spectra, if present in
% the basis set, and if they were selected to be included.
%
% The other basis functions will be discarded.
% 
% OUTPUTS:
% basisSetOut = FID-A basis set container that only contains the basis
%               functions specified in metabList
%
% INPUTS:
% basisSetIn  = FID-A basis set container (created with fit_makeBasis).
% metabList   = Structure (created with fit_createMetabList) containing
%               flags for each metabolite/MM/lipid basis function that is 
%               supposed to be included in the basis set.
% fitMM       = Flag determining whether MM/lipid basis functions are being
%               kept in the output basis set. 1 = Yes (default), 0 = No.

function basisSetOut = fit_selectMetabs(basisSetIn, metabList, fitMM)

% Parse input arguments
if nargin<3
    fitMM = 1;
end
% Save all available metabolite names in a cell
all_mets = {'AcAc','Ace','AcO','Ala','Asc','Asp','bHB','bHG','Cit','Cr','CrCH2','Cr_Methyl','Cr_Methylene','Cystat','EA','EtOH','GABA','Glc','Gln' ...
    ,'Glu','Gly','GPC','GPC_Cho','GPC_Glycerol','GPC_Trimethyl','GSH','Gua','H2O','HCar','ILc','Lac','Lys','mI','Ins','MSM','NAA','NAA_Ace','NAA_Asp'...
    ,'NAAG','NAAG_Ace','NAAG_Asp','NAAG_Glu','PCh','PCh_Cho','PCh_Trimethyl','PCr','PCr_Methyl','PCr_Methylene','PE','Phenyl' ...
    ,'Pyr','Ser','sI','Scyllo','Suc','Tau','Thr','Tryp','Tyros','Val','MMexp','MMmeas'};

% Duplicate the input basis set
basisSetOut = basisSetIn;

% MM/lipid basis function names that may be included, depending on fitMM
switch fitMM
    case 2
    all_MMs = {'MMexp'};
    otherwise
    all_MMs = {'MM09','MM12','MM14','MM17','MM20','Lip09','Lip13','Lip20'};
end

% Build the keep-mask by NAME, in the original order of the basis set, so
% that the position of any basis function (e.g. mI, sI at the end) does not
% matter.
nBasis = numel(basisSetIn.name);
keep   = false(nBasis,1);
isMM   = false(nBasis,1);
isMet  = false(nBasis,1);
for kk = 1:nBasis
    nm = basisSetIn.name{kk};
    if ismember(nm, all_MMs)
        % MM/lipid: included if flagged in osp_FitInitialise
        isMM(kk) = true;
        keep(kk) = (fitMM == 1) || (fitMM == 2 && strcmp(nm,'MMexp'));
    elseif ismember(nm, all_mets)
        % Metabolite: included if flagged in metabList
        isMet(kk) = true;
        keep(kk)  = isfield(metabList, nm) && logical(metabList.(nm));
    end
    % Anything else is discarded
end

% Remove the name, the FIDs and the specs of discarded basis functions.
% Also update the numbers for metabolite and MM/lipid basis functions
basisSetOut.nMets  = sum(keep & isMet);
basisSetOut.nMM    = sum(keep & isMM);
basisSetOut.name   = basisSetOut.name(keep);
basisSetOut.fids   = basisSetOut.fids(:,keep,:);
basisSetOut.specs  = basisSetOut.specs(:,keep,:);

end