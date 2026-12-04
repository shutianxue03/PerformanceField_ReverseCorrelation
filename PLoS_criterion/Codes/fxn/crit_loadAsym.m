function A = crit_loadAsym(cfg, critSrc)
%crit_loadAsym  Per-observer asymmetries from the compiled n12_n1000.mat.
%
% critSrc : 'SDT' (default) = behavioural SDT criterion, criterion_allSubj,
%           one value per observer x location;
%           'NOM' = Model B2 'CriterionNOM' (parameter 3), one value per
%           resampling iteration, so critDiff / critShiftIndex are [nIter x nSubj]
%           and crit_A / crit_B are medians across iterations.
%
% Conventions follow SX_analysis5_NOM_trialWise.m (section 11, CorrAsym):
%   CS, gain, additive noise: normalized index (A-B)/(A+B) x 100 (%),
%     computed per resampling iteration, then summarized by the median
%     across iterations (inside crit_corrAsymStats).
%   Criterion: plain difference A - B (SDT units), because c can be <= 0.
% HM (6) and VM (7) in the compiled arrays are the means of the two single
% locations (LHM/RHM, UVM/LVM), as computed when the arrays were compiled.
%
% Output A(iAsym) with fields:
%   name, locA, locB, critDiff [1 x nSubj], critShiftIndex [1 x nSubj] (%), critShift (k),
%   CS [1 x nSubj],
%   gain, kappa, SFgain, SFwidth, Nadd, Nshared [nIter x nSubj] (see crit_measY),
%   crit_A, crit_B [nSubj x 1]

L = load(cfg.fileCompiled, 'CS_allSubj', 'criterion_allSubj', 'margParams_ORI_allCond', 'margParams_SF_allCond', 'params_allCond');
assert(size(L.CS_allSubj, 1) == cfg.nSubj, 'Compiled file has %d observers, expected %d.', size(L.CS_allSubj, 1), cfg.nSubj);

fxn_index = @(a, b) (a - b) ./ (a + b) * 100;

if nargin < 2 || isempty(critSrc), critSrc = 'SDT'; end
getN = @(loc, ip) squeeze(L.params_allCond(cfg.iModelA, cfg.iModelB_noise, loc, :, :, ip));   % [nSubj x nIter]
switch critSrc
    case 'SDT', getCrit = @(loc) L.criterion_allSubj(:, loc);   % [nSubj x 1]
    case 'NOM', getCrit = @(loc) getN(loc, cfg.iParam_cNOM);    % [nSubj x nIter]
    otherwise, error('Unknown criterion source: %s', critSrc);
end

% One shift for all criteria: the lowest criterion among HM, VM, LVM, UVM
% (all iterations, for c_NOM) becomes cfg.critShiftMin
locsAsym = unique([cfg.asymPairs{:}]);
critAll = arrayfun(@(loc) min(getCrit(loc), [], 'all'), locsAsym);
critShift = cfg.critShiftMin - min(critAll);

for iAsym = 1:numel(cfg.asymNames)
    locA = cfg.asymPairs{iAsym}(1);
    locB = cfg.asymPairs{iAsym}(2);

    A(iAsym).name = cfg.asymNames{iAsym}; %#ok<*AGROW>
    A(iAsym).locA = locA;
    A(iAsym).locB = locB;

    % Criterion: difference, and shifted index c' = c + k (k common to all; see PLoS_crit_settings)
    cA = getCrit(locA); cB = getCrit(locB);                 % [nSubj x 1] (SDT) or [nSubj x nIter] (NOM)
    A(iAsym).critSrc = critSrc;
    A(iAsym).crit_A = median(cA, 2);                        % per observer (median across iterations for NOM)
    A(iAsym).crit_B = median(cB, 2);
    A(iAsym).critDiff = (cA - cB)';                         % [1 x nSubj] or [nIter x nSubj]
    A(iAsym).critShift = critShift;
    A(iAsym).critShiftIndex = fxn_index(cA + critShift, cB + critShift)';

    % Contrast sensitivity: one value per observer
    A(iAsym).CS = fxn_index(L.CS_allSubj(:, locA), L.CS_allSubj(:, locB))';

    % Per-iteration quantities (template set / Model B2): [nSubj x nIter] -> index [nIter x nSubj]
    getORI = @(loc, ip) squeeze(L.margParams_ORI_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    getSF  = @(loc, ip) squeeze(L.margParams_SF_allCond(cfg.iModelA, cfg.iModelB_tmpl, loc, :, :, cfg.iDataset_RC, ip));
    A(iAsym).gain    = fxn_index(getORI(locA, cfg.iParam_gain),   getORI(locB, cfg.iParam_gain))';    % ORI gain
    A(iAsym).kappa   = fxn_index(getORI(locA, cfg.iParam_kappa),  getORI(locB, cfg.iParam_kappa))';   % ORI selectivity
    A(iAsym).SFgain  = fxn_index(getSF(locA, cfg.iParam_SFgain),  getSF(locB, cfg.iParam_SFgain))';   % SF gain
    A(iAsym).SFwidth = fxn_index(getSF(locA, cfg.iParam_SFwidth), getSF(locB, cfg.iParam_SFwidth))';  % SF bandwidth
    A(iAsym).Nadd    = fxn_index(getN(locA, cfg.iParam_Nadd),     getN(locB, cfg.iParam_Nadd))';      % additive noise
    A(iAsym).Nshared = fxn_index(getN(locA, cfg.iParam_Nshared),  getN(locB, cfg.iParam_Nshared))';   % shared noise
end
end
