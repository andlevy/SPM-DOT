function [D,SPM] = dot_glm_first_tsnr(S)

% Computes temporal SNR image after correcting for a contrast from SPM general linear model
%
%   This function executes the following steps:
%   1.  Compute F-Contrasts of the kind "All-but-selected regressors"
%      	run spm_write_residuals to retrieve Y-Yc = Y0 + e
%       (note that roles of Y0 and Yc are swapped compared to in spm_spm,
%       since we are interested in Residuals that do *not* stem from our
%       regressors, but the other ones!
%   2.  Compute tSNR images using mean(Residuals)/std(Residuals) from
%       F-contrasts from (1.), save as nii-files tsnr_con<iC>.nii
%   3.  Compute tSNR for contrast of comparison, default:
%       preprocessed time-series, after pre-whitening and
%       highpass-filtering (i.e. K*W*Y), saved as nii-files
%       using a recursive call to this function
%   4.  Compute tSNR ratio images from (3.) and (2.), save as nii-files
%       tsnr_con<iC>vs<iCRatio>.nii
%
% IN
%   SPM     SPM variable (in SPM.mat, or file name) after parameter and
%           contrast estimation
%   iC      Contrast of interest for which tSNR is computed
%           iC = 0 computes tSNR of the raw image time series after
%               pre-whitening and filtering, but without any model
%               confound regressors removed. (default)
%           iC = NaN computes tSNR after removing the full model (including
%               the mean), and is therefore equivalent to sqrt(1/ResMS)
%   iCForRatio
%           For computation of relative tSNR.
%           Contrast index whose tSNR image should be used as a
%           denominator for tSnrRatioImage = tSNRiC./tSNRiCForRatio;
%           tSNR is compared to the tSNR image of the specified contrast
%           (0 for raw tSNR). The corresponding tSNR-image will be created
%           default = 0 (raw tSNR); Leave [] to not compute ratio of tSNRs
%   doInvert true (default for iC > 0 and ~nan) or false
%           typically, one is interested in the tSNR *after* correcting for
%           the contrast in question. To compute this, one has to look at
%           the residuals of the inverse F-contrast that excludes all but
%           the contrast of interest, i.e. eye(nRegressors) - xcon
%           Thus, this function computes this contrast per default and goes
%           from there determining residuals etc.
%   doSaveNewContrasts
%           true or false (default)
%           if true, the temporary contrasts created by inversion of
%           selected columns will be saved into the SPM structure.
%           Otherwise, all temporary data will be removed.
%
% OUT
%   tSnrImage   [nX,nY,nZ] image matrix holding tSNR when only including regressors in
%               contrast iC in design matrix;
%               i.e. gives the effect of
%                       mean(Xc*bc + e)/std(Xc*bc + e)
%               if Xc hold only regressors of iC
%
%               NOTE: If you want to estimate the effect of a noise
%               correction using some regressors, the Contrast with index
%               iC should actually contain an F-contrast *EXCLUDING* these
%               regressors, because everything else constitutes the
%               regressors of interest
%   fileTsnr    tsnr_con<iC>.nii
%               path and file name of tSNR image, if doSave was true
%   tSnrRatioImage
%               tSNR_con<iC>./tSNR_con<iCForRatio>
%               (if iCForRatio was specified)
%   fileTsnrRatio
%               tsnr_con<iC>vs<iCRatio>.nii
%               file where tSnrRatio was saved
%
% EXAMPLE
%   compute_tsnr_spm
%
%   See also spm_write_residuals spm_FcUtil

% Author: Lars Kasper
% Created: 2014-12-10
% Copyright (C) 2014 Institute for Biomedical Engineering, ETH/Uni Zurich.

iC1         = S.iC;
iC0         = S.iCForRatio;
D           = dot_load(S);
SPM         = dot_load(S.spm);


spm_swd     = SPM.swd;

swd = fullfile(SPM.swd,'tSNR');
if ~exist(swd,'dir')
    mkdir(swd)
end
cd(swd)

% Estimate tSNR baseline
%--------------------------------------------------------------------------
if iC0 > 0 && ~isnan(iC0)
    [iC0,SPM] = create_inverse_contrast(SPM,iC0,swd);
end
V0  = create_tsnr(SPM,iC0,swd);


for ic1 = 1:length(iC1)

    % Estimate tSNR interest
    %----------------------------------------------------------------------
    [c1,SPM]  = create_inverse_contrast(SPM,iC1(ic1),swd);
    [V1,SPM]  = create_tsnr(SPM,c1,swd);

    % Compute ratio
    %----------------------------------------------------------------------
    [VR,SPM]  = create_ratio(SPM,V0,V1,iC0,c1,swd);

end

SPM.swd     = spm_swd;
save(fullfile(SPM.swd,'SPM.mat'),'SPM')


function [iC1,SPM] = create_inverse_contrast(SPM,iC,swd)

if ~isequal(SPM.xCon(iC).STAT, 'F')
    error('Can only invert F-contrasts');
end

name            = ['All but: ' SPM.xCon(iC).name];
xname           = extractfield(SPM.xCon,'name');
iC1             = find(ismember(xname,name));

if isempty(iC1)

    iColCon         = find(sum(SPM.xCon(iC).c'));
    Fc              = spm_FcUtil('Set',name, 'F', 'iX0', iColCon, SPM.xX.xKXs);
    SPM.xCon(end+1) = Fc;
    SPM             = spm_contrasts(SPM,numel(SPM.xCon));
    iC1             = numel(SPM.xCon);   % use this for computation

end

function [Vsnr,SPM] = create_tsnr(SPM,iC,swd)

SPM.swd     = swd;
fileTsnr    = fullfile(swd, sprintf('tSNR_con%04d.gii', iC));
ResImage    = dot_glm_residuals(SPM,iC)';

% VRes        = spm_write_residuals(SPM, iC);
% nVolumes    = numel(VRes);
% for iVol = 1:nVolumes
%     VRes(iVol).fname = fullfile(swd, VRes(iVol).fname);
% end
% ResImage    = spm_data_read(VRes);

meanImage   = mean(ResImage, 2);
stdImage    = std(ResImage, 0, 2);
tSNR        = meanImage./stdImage;

Vsnr        = deal(struct(...
    'fname',    fileTsnr,...
    'dim',      size(tSNR),...
    'dt',       [spm_type('float64') spm_platform('bigend')],...
    'mat',      eye(4),...
    'pinfo',    [1 0 0]',...
    'descrip',  'tSNR'));

Vsnr   = spm_data_hdr_write(Vsnr);
Vsnr   = spm_data_write(Vsnr, tSNR);
SPM    = append_volume(SPM,Vsnr);

% % clean up all created residual files
% %--------------------------------------------------------------------------
% delete(fullfile(swd, 'Res_*.gii'));
% delete(fullfile(swd, 'Res_*.dat'));

function [Vsnr,SPM] = create_ratio(SPM,V0,V1,iC0,iC1,swd)

tSnr0           = spm_data_read(V0);
tSnr1           = spm_data_read(V1);
tSnrR           = tSnr1./tSnr0;
fileTsnrR       = fullfile(swd,sprintf('tSNRRatio_con%04dvs%04d.gii', iC1, iC0));

Vsnr = deal(struct(...
    'fname',    fileTsnrR,...
    'dim',      V0(1).dim,...
    'dt',       [spm_type('float64') spm_platform('bigend')],...
    'mat',      V0(1).mat,...
    'pinfo',    [1 0 0]',...
    'descrip',  'tSNR_ratio'));

Vsnr   = spm_data_hdr_write(Vsnr);
Vsnr   = spm_data_write(Vsnr,tSnrR);
SPM    = append_volume(SPM,Vsnr);

function SPM = append_volume(SPM,V)

if ~isfield(SPM,'Vtsnr')
    i = 1;
else
    fname   = extractfield(SPM.Vtsnr,'fname');
    i       = find(ismember(fname,V.fname));
    if isempty(i)
        i   = numel(SPM.Vtsnr)+1;
    end
end

SPM.Vtsnr(i) = V;

