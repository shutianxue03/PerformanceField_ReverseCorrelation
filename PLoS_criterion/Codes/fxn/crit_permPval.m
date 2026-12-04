function p = crit_permPval(nullStats, obsStat, type_tail)
%crit_permPval  Permutation p-value with +1 correction.
% Same rule as the local fxn_perm_pval helper in fxn_drawCorrAsym.m.
nullStats = nullStats(~isnan(nullStats));
n = numel(nullStats);
switch lower(type_tail)
    case {'both','two','two-sided','twosided'}
        p = (1 + sum(abs(nullStats) >= abs(obsStat))) / (n + 1);
    case {'right','greater'}
        p = (1 + sum(nullStats >= obsStat)) / (n + 1);
    case {'left','less'}
        p = (1 + sum(nullStats <= obsStat)) / (n + 1);
    otherwise
        error('Unknown type_tail: %s', type_tail);
end
end
