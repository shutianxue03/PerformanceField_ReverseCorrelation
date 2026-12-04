function [med, lb, ub] = crit_bootGroupMedian(data_allSubj, CI_level, cfg)
%crit_bootGroupMedian  Group median across observers with a bootstrapped CI.
%
% data_allSubj : [nSubj x nCond]. Observers are resampled with replacement
% (rng(seedBoot,'twister'), randi as in fxn_drawBars); the group median is
% computed on each sample; returns the median and CI_level interval of the
% bootstrap distribution (getCI). For a paired difference pass one column.

[nSubj, nCond] = size(data_allSubj);
rng(cfg.seedBoot, 'twister');
indRand_allBoot = randi(nSubj, [cfg.nBoot, nSubj]);
med_allBoot = nan(cfg.nBoot, nCond);
for iBoot = 1:cfg.nBoot
    med_allBoot(iBoot, :) = median(data_allSubj(indRand_allBoot(iBoot, :), :), 1, 'omitnan');
end
[~, lb, ub] = getCI(med_allBoot, 1, 1, CI_level, 0);
med = median(data_allSubj, 1, 'omitnan');
lb = reshape(lb, 1, []); ub = reshape(ub, 1, []);
end
