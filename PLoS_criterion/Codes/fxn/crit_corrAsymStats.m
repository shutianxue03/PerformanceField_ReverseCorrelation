function S = crit_corrAsymStats(X_allIter_allSubj, Y_allIter_allSubj, CI_level, type_tail, cfg)
%crit_corrAsymStats  Spearman correlation statistics across observers.
%
% Repeats the statistics computed inside fxn_drawCorrAsym.m (which only
% plots and returns nothing), so the numbers can go into a table:
%   1) per-observer median across iterations
%   2) observed Spearman rho on the medians
%   3) permutation p-value: shuffle observer labels of Y
%      (nPerm, rng(seedPerm,'twister'), +1 correction)
%   4) bootstrap over observers (nBoot, rng(seedBoot,'twister')): median
%      and CI_level interval of the bootstrapped rho, via getCI
%
% Inputs
%   X_allIter_allSubj, Y_allIter_allSubj : [nIter x nSubj] (nIter may be 1)
%   CI_level  : 0.95 (two-tailed) or 0.90 (one-tailed)
%   type_tail : 'both' | 'right' | 'left' | 'min' -> which permutation p is S.p
%               ('min' = min(left, right), the one-tailed p fxn_drawCorrAsym prints)
%
% Output struct S: rho_obs, rho_bootMed, rho_lb, rho_ub, p, p_L, p_2, p_R,
%                  x_med, y_med, y_lb68, y_ub68, n

nSubj = cfg.nSubj;
if size(X_allIter_allSubj, 2) ~= nSubj, X_allIter_allSubj = X_allIter_allSubj'; end
if size(Y_allIter_allSubj, 2) ~= nSubj, Y_allIter_allSubj = Y_allIter_allSubj'; end

[x_med, ~, ~] = getCI(X_allIter_allSubj, 1, 1, 0.68);
[y_med, y_lb68, y_ub68] = getCI(Y_allIter_allSubj, 1, 1, 0.68);
x_obs = x_med(:); y_obs = y_med(:);

rho_obs = corr(x_obs, y_obs, 'Type', 'Spearman', 'Rows', 'complete');

% Permutation (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, nSubj, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(nSubj));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    rho_perm(iPerm) = corr(x_obs, y_obs(double(indRand_allPerm(iPerm, :))), 'Type', 'Spearman', 'Rows', 'complete');
end
p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers (same RNG pattern as fxn_drawCorrAsym)
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [cfg.nBoot, nSubj], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    rho_boot(iBoot) = corr(x_obs(ind), y_obs(ind), 'Type', 'Spearman', 'Rows', 'complete');
end
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot, 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    case 'min',   p = min(p_L, p_R);   % one-tailed in the observed direction, as printed by fxn_drawCorrAsym
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'x_med', x_obs, 'y_med', y_obs, 'y_lb68', y_lb68(:), 'y_ub68', y_ub68(:), 'n', sum(~isnan(x_obs) & ~isnan(y_obs)));
end
