function S = crit_partialSpearman(x, y, z, CI_level, type_tail, cfg)
%crit_partialSpearman  Partial Spearman correlation of x and y controlling for z.
%
% Observed value: partialcorr(x, y, z, 'Type', 'Spearman'), i.e. Pearson
% correlation of the rank residuals of x and y after regressing each on rank(z).
%
% Permutation p-value (Freedman & Lane, 1983) on ranks:
%   fit rank(y) on rank(z); permute the residuals across observers; add them
%   back to the fitted values; recompute the partial correlation.
%   Permutation indices are drawn as in fxn_drawCorrAsym
%   (rng(seedPerm,'twister'), one randperm per permutation, +1 correction).
%
% Bootstrap CI: resample observers with replacement (rng(seedBoot,'twister'),
%   randi as in fxn_drawCorrAsym), recompute the partial Spearman on each
%   sample, report median and CI_level interval via getCI.
%
% Inputs: x, y, z are [nSubj x 1] per-observer values.

x = x(:); y = y(:); z = z(:);
ok = ~isnan(x) & ~isnan(y) & ~isnan(z);
x = x(ok); y = y(ok); z = z(ok);
n = numel(x);

rho_obs = partialcorr(x, y, z, 'Type', 'Spearman');

% Freedman-Lane on ranks
rx = tiedrank(x); ry = tiedrank(y); rz = tiedrank(z);
Z = [ones(n, 1), rz];
ry_hat = Z * (Z \ ry);
ey = ry - ry_hat;
ex = rx - Z * (Z \ rx);

rng(cfg.seedPerm, 'twister');
indRand_allPerm = zeros(cfg.nPerm, n, 'uint16');
for iPerm = 1:cfg.nPerm
    indRand_allPerm(iPerm, :) = uint16(randperm(n));
end
rho_perm = nan(cfg.nPerm, 1);
for iPerm = 1:cfg.nPerm
    ry_star = ry_hat + ey(double(indRand_allPerm(iPerm, :)));
    ey_star = ry_star - Z * (Z \ ry_star);
    rho_perm(iPerm) = corr(ex, ey_star);
end
rho_check = corr(ex, ey);
assert(abs(rho_check - rho_obs) < 1e-10, 'Rank-residual partial rho does not match partialcorr.');

p_L = crit_permPval(rho_perm, rho_obs, 'left');
p_2 = crit_permPval(rho_perm, rho_obs, 'both');
p_R = crit_permPval(rho_perm, rho_obs, 'right');

% Bootstrap over observers
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(n, [cfg.nBoot, n], 'uint16');
rho_boot = nan(cfg.nBoot, 1);
for iBoot = 1:cfg.nBoot
    ind = double(indRand_allBoot(iBoot, :));
    xb = x(ind); yb = y(ind); zb = z(ind);
    if numel(unique(zb)) < 2 || numel(unique(xb)) < 2 || numel(unique(yb)) < 2, continue; end
    rho_boot(iBoot) = partialcorr(xb, yb, zb, 'Type', 'Spearman');
end
nBootValid = sum(~isnan(rho_boot));
[rho_bootMed, rho_lb, rho_ub] = getCI(rho_boot(~isnan(rho_boot)), 1, 1, CI_level);

switch lower(type_tail)
    case 'both',  p = p_2;
    case 'right', p = p_R;
    case 'left',  p = p_L;
    otherwise, error('Unknown tail: %s', type_tail);
end

S = struct('rho_obs', rho_obs, 'rho_bootMed', rho_bootMed, 'rho_lb', rho_lb, 'rho_ub', rho_ub, ...
    'p', p, 'p_L', p_L, 'p_2', p_2, 'p_R', p_R, 'tail', type_tail, 'CI_level', CI_level, ...
    'n', n, 'nBootValid', nBootValid);
end
