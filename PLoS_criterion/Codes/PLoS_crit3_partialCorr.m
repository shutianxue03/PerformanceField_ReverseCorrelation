%% PLoS_crit3_partialCorr
% Analysis 3: the paper's key asymmetry correlations, repeated as partial
% Spearman correlations controlling for criterion asymmetry (difference).
%
%   CS asymmetry vs orientation-gain asymmetry : one-tailed (right), 90% CI
%   CS asymmetry vs additive-noise asymmetry   : two-tailed, 95% CI
% for both HVA and VMA.
%
% x, y = per-observer medians across the 1000 resampling iterations of the
% asymmetry index (A-B)/(A+B) x 100; z = criterion difference A - B.
% Zero-order statistics: crit_corrAsymStats (= fxn_drawCorrAsym).
% Partial statistics: crit_partialSpearman (Freedman-Lane permutation on
% ranks, 1e4, seed 1; bootstrap over observers, 1e4, seed 2).
%
% Direction of the one-tailed test: the paper's CS-gain correlation is
% positive (higher CS asymmetry with higher gain asymmetry), so the right tail.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));

A = crit_loadAsym(cfg);
nIter = size(A(1).gain, 1);

tests = struct('field', {'gain', 'Nadd'}, 'label', {'orientation gain', 'additive internal noise'}, ...
    'tail', {'right', 'both'}, 'CI', {cfg.CI90, cfg.CI95}, ...
    'tailName', {'one-tailed (positive)', 'two-tailed'});

T = table();
res = struct();
for iAsym = 1:numel(A)
    nm = A(iAsym).name;
    for iT = 1:numel(tests)
        X = repmat(A(iAsym).CS, nIter, 1);
        Y = A(iAsym).(tests(iT).field);
        S0 = crit_corrAsymStats(X, Y, tests(iT).CI, tests(iT).tail, cfg);           % zero-order (paper)
        SP = crit_partialSpearman(S0.x_med, S0.y_med, A(iAsym).critDiff(:), tests(iT).CI, tests(iT).tail, cfg);
        res(iAsym, iT).S0 = S0; res(iAsym, iT).SP = SP;

        meas = sprintf('CS %s vs %s %s', nm, tests(iT).label, nm);
        T = [T; crit_row('3_partialCorr', 'group', meas, 'zero-order (paper)', 'Spearman rho (observed, on observer medians)', ...
            S0.rho_obs, nan, nan, nan, tests(iT).tailName, S0.p, S0.n, 'rho (unitless)', 'permutation: shuffle observer labels')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, 'zero-order (paper)', 'Spearman rho (bootstrap median)', ...
            S0.rho_bootMed, S0.rho_lb, S0.rho_ub, tests(iT).CI, tests(iT).tailName, S0.p, S0.n, 'rho (unitless)', 'bootstrap over observers')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, sprintf('partial, controlling for criterion %s (difference)', nm), ...
            'partial Spearman rho (observed)', SP.rho_obs, nan, nan, nan, tests(iT).tailName, SP.p, SP.n, 'rho (unitless)', ...
            'Freedman-Lane permutation on ranks')]; %#ok<AGROW>
        T = [T; crit_row('3_partialCorr', 'group', meas, sprintf('partial, controlling for criterion %s (difference)', nm), ...
            'partial Spearman rho (bootstrap median)', SP.rho_bootMed, SP.rho_lb, SP.rho_ub, tests(iT).CI, tests(iT).tailName, SP.p, SP.n, ...
            'rho (unitless)', sprintf('bootstrap over observers (%d of %d samples valid)', SP.nBootValid, cfg.nBoot))]; %#ok<AGROW>

        fprintf('%s %-24s zero-order rho=%.2f [%.2f, %.2f] p=%.3f | partial rho=%.2f [%.2f, %.2f] p=%.3f (%s, %.0f%% CI)\n', ...
            nm, tests(iT).label, S0.rho_bootMed, S0.rho_lb, S0.rho_ub, S0.p, SP.rho_bootMed, SP.rho_lb, SP.rho_ub, SP.p, ...
            tests(iT).tailName, tests(iT).CI*100);
    end
end
T_crit3 = T;
save(fullfile(cfg.outDir, 'PLoS_crit3_partialCorr.mat'), 'T_crit3', 'res');
fprintf('Analysis 3 done.\n');
