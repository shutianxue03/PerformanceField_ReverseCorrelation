function Lc = crit_loadLocValues(cfg, critSrc)
%crit_loadLocValues  Per-observer, per-location values for the location-level
% correlations (top row of the analysis 2 figure), as in the paper's
% fxn_drawCorr figures (locations L653 = HM, LVM, UVM).
%
% critSrc : 'SDT' (default) or 'NOM' (see crit_loadAsym)
% Output Lc:
%   locs    [1 x 3]               location indices (6 HM, 5 LVM, 3 UVM)
%   crit    [nSubj x 3]           c_SDT (z units), criterion_allSubj   (SDT)
%           [nSubj x 3 x nIter]   c_NOM, Model B2 parameter 3           (NOM)
%   CS      [nSubj x 3]           contrast sensitivity (1/contrast), CS_allSubj
%   gain, kappa, SFgain, SFwidth, Nadd, Nshared   [nSubj x 3 x nIter]  (see crit_measY)

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
Lc.locs = cfg.locsCorr;
L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'params_allCond');
Lc.CS   = L.CS_allSubj(:, Lc.locs);
% [3 x nSubj x nIter] -> [nSubj x 3 x nIter]
toSL = @(v) permute(squeeze(v), [2 1 3]);
ORI = @(ip) toSL(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
SF  = @(ip) toSL(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, Lc.locs, :, :, cfg.iDataset_RC, ip));
N   = @(ip) toSL(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, Lc.locs, :, :, ip));
switch critSrc
    case 'SDT', Lc.crit = L.criterion_allSubj(:, Lc.locs);
    case 'NOM', Lc.crit = N(cfg.iParam_cNOM);
    otherwise, error('Unknown criterion source: %s', critSrc);
end
Lc.gain    = ORI(cfg.iParam_gain);
Lc.kappa   = ORI(cfg.iParam_kappa);
Lc.SFgain  = SF(cfg.iParam_SFgain);
Lc.SFwidth = SF(cfg.iParam_SFwidth);
Lc.Nadd    = N(cfg.iParam_Nadd);
Lc.Nshared = N(cfg.iParam_Nshared);
end
