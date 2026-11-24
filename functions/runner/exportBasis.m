function exportBasis(basis, MRS_opt, editTarget, metablist)
% EXPORTBASIS Write the LCModel .BASIS files and plots of a basis set.
%
%   exportBasis(basis, MRS_opt, editTarget, metablist) writes one LCModel
%   .BASIS file per sub-spectrum (UnEdited: 1; MEGA: off, on, diff1, sum;
%   HERMES/HERCULES: a, b, c, d, diff1, diff2, sum) to MRS_opt.save_dir and
%   saves a plot of each (basis-set_<name>.fig/.m/.pdf). The file name is
%   <Bo>T_<vendor>_<seq>_<localization>_<implementation>_<editTarget>_TE<TE>_<subspectrum>.BASIS.
%
%   See also run_simulations_cloud, io_writelcmBASIS, fit_plotBasis.

vendor          = MRS_opt.vendor;
seq             = MRS_opt.seq;
localization    = MRS_opt.localization;
implementation  = MRS_opt.implementation;
save_dir        = MRS_opt.save_dir;
TE              = MRS_opt.TE;

basis.vendor    = vendor;
basis.seq       = seq;
basis.localization = localization;

switch seq
    case 'UnEdited'
        subspec = 1;
        subspecName = {''};
    case 'MEGA'
        subspec = [1 2 3 4];
        subspecName = {'off','on','diff1','sum'};
    case 'HERMES'
        subspec = [1 2 3 4 5 6 7];
        subspecName = {'a','b','c','d','diff1','diff2','sum'};
    case 'HERCULES'
        subspec = [1 2 3 4 5 6 7];
        subspecName = {'a','b','c','d','diff1','diff2','sum'};
end

if isempty(editTarget)
    spacer = '';
else
    spacer = '_';
end

for ss = 1:length(subspec)
    outfile   = fullfile(save_dir, [num2str(MRS_opt.Bo) 'T_' vendor '_' seq '_' localization '_' implementation '_' editTarget spacer 'TE' num2str(TE) '_' subspecName{ss} '.BASIS']);
    io_writelcmBASIS(basis,outfile,vendor,seq,metablist,subspec(ss));

    % generate plot of metabolite signal from basis set
    out = fit_plotBasis(basis, ss, 1);
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'mfig');
    saveas(out,fullfile(save_dir,['basis-set' '_' subspecName{ss}]),'pdf');
    close;
end
end
