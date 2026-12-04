%% PLoS_crit2_corrAsym
% Analysis 2: decision-criterion asymmetry vs key measures, for two
% criterion sources (cfg.critSources), one figure each:
%   c_SDT : behavioural SDT criterion (criterion_allSubj, mean over sessions;
%           one value per observer x location; z units)
%   c_NOM : criterion of the noisy-observer model B2 ('CriterionNOM',
%           parameter 3; one value per resampling iteration; a.u.)
%
% Figure layout (crit_plotCorrAsym):
%   top row   : location-level correlations of the criterion with each
%               measure, drawn by the paper's fxn_drawCorr (HM, LVM, UVM;
%               location-adjusted Pearson r, 95% bootstrap CI, permutation p)
%   rows 2-3  : HVA (HM vs VM) and VMA (LVM vs UVM) asymmetry correlations.
%               x = shifted-criterion index (c'(A) - c'(B)) / (c'(A) + c'(B)) x 100,
%               c' = c + k, with one k per source so the lowest criterion
%               (all observers, locations, and iterations) becomes
%               cfg.critShiftMin (= 1). The unshifted index was dropped: c can
%               be negative, so it flipped sign and exploded near c(A)+c(B) = 0.
%               y = the paper's asymmetry index (A-B)/(A+B) x 100 (%).
%               Spearman rho on per-observer medians across iterations;
%               permutation p (observer labels of Y shuffled); bootstrap CI over
%               observers. Tails follow the paper's rule, per column: if the
%               location-level (top-row) correlation has p < .05, the HVA and
%               VMA tests are one-tailed with 90% CIs (p = min of left/right
%               tails, as fxn_drawCorrAsym prints); otherwise two-tailed with
%               95% CIs. Statistics via crit_corrAsymStats, which reproduces
%               fxn_drawCorrAsym (see PLoS_crit0_checkHelper).
% Columns (measures): see fxn/crit_measY.m.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));
set(0, 'DefaultFigureVisible', cfg.figVisible);

measY = crit_measY();   % figure columns
names = cfg.namesLocComb;
T = table();
R2 = struct();          % saved results, one element per criterion source

for iSrc = 1:numel(cfg.critSources)
    src = cfg.critSources(iSrc);
    sfx = ['_c' src.key];                                     % suffix for the 'analysis' column
    A = crit_loadAsym(cfg, src.key);
    nIter = size(A(1).gain, 1);
    xVer = crit_xVersions(A(1).critShift, src.tex, src.units);
    xVer = xVer(strcmp({xVer.key}, cfg.analysis2_xKey));      % version used in the figure
    xv = xVer(1);

    % Per-observer and group values of the x-axis measure
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        xAll = A(iAsym).(xv.field);
        xObs = median(xAll, 1);                               % per observer (median across iterations for c_NOM)
        comp = sprintf(xv.defFmt, locA, locB, locA, locB);
        for isubj = 1:cfg.nSubj
            T = [T; crit_row(['2_x_perObserver' sfx], cfg.subjList{isubj}, sprintf('%s %s', xv.name, nm), comp, ...
                xv.statistic, xObs(isubj), nan, nan, nan, '', nan, 1, xv.units, ...
                sprintf('%s(%s) = %.3f; %s(%s) = %.3f (medians across iterations for c_NOM)', ...
                src.key, locA, A(iAsym).crit_A(isubj), src.key, locB, A(iAsym).crit_B(isubj)))]; %#ok<AGROW>
        end
        [m, lb, ub] = crit_bootGroupMedian(xObs(:), cfg.CI95, cfg);
        T = [T; crit_row(['2_x_group' sfx], 'group', sprintf('%s %s', xv.name, nm), comp, ...
            'median', m, lb, ub, cfg.CI95, '', nan, cfg.nSubj, xv.units, sprintf('bootstrap CI over observers; shift k = %.4f', A(1).critShift))]; %#ok<AGROW>
    end

    % Asymmetry correlations [asymmetry x measure]
    res = struct();
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        X = A(iAsym).(xv.field);
        if size(X, 1) == 1, X = repmat(X, nIter, 1); end
        for iY = 1:numel(measY)
            Yraw = A(iAsym).(measY(iY).field);
            if size(Yraw, 1) == 1, Yraw = repmat(Yraw, nIter, 1); end
            res(iAsym, iY).S = crit_corrAsymStats(X, Yraw, cfg.CI95, 'both', cfg);   % two-tailed default
        end
    end

    % Figure (top row computed by fxn_drawCorr inside crit_plotCorrAsym; the
    % tail rule is applied there and the final asymmetry statistics returned)
    Lc = crit_loadLocValues(cfg, src.key);
    fileFig = fullfile(cfg.figDir, src.fig);
    if ~exist(fileparts(fileFig), 'dir'), mkdir(fileparts(fileFig)); end
    [corrStats, res] = crit_plotCorrAsym(cfg, res, A, measY, fileFig, xv, Lc);

    % Asymmetry correlation statistics (after the tail rule)
    for iAsym = 1:numel(A)
        nm = A(iAsym).name;
        locA = names{A(iAsym).locA}; locB = names{A(iAsym).locB};
        for iY = 1:numel(measY)
            S = res(iAsym, iY).S;
            if strcmp(S.tail, 'min')
                strTail = 'one-tailed (observed direction)';
                noteTail = sprintf('one-tailed because the location-level correlation is significant (p = %.3f)', corrStats(iY).PearsonR(4));
            else
                strTail = 'two-tailed';
                noteTail = sprintf('two-tailed because the location-level correlation is not significant (p = %.3f)', corrStats(iY).PearsonR(4));
            end
            meas = sprintf('%s %s vs %s %s', measY(iY).label, nm, xv.name, nm);
            comp = sprintf(['x: ' xv.defFmt '; y: (%s-%s)/(%s+%s) x 100'], locA, locB, locA, locB, locA, locB, locA, locB);
            T = [T; crit_row(['2_corr_' xv.key sfx], 'group', meas, comp, ...
                'Spearman rho (observed, on observer medians)', S.rho_obs, nan, nan, nan, strTail, S.p, S.n, 'rho (unitless)', ...
                ['permutation: shuffle observer labels, 1e4, seed 1; ' noteTail])]; %#ok<AGROW>
            T = [T; crit_row(['2_corr_' xv.key sfx], 'group', meas, comp, ...
                'Spearman rho (bootstrap median)', S.rho_bootMed, S.rho_lb, S.rho_ub, S.CI_level, strTail, S.p, S.n, 'rho (unitless)', ...
                ['bootstrap over observers, 1e4, seed 2 (value shown in the figure); ' noteTail])]; %#ok<AGROW>
        end
    end

    % Location-level correlation statistics (as returned by fxn_drawCorr)
    locNames = strjoin(names(Lc.locs), ', ');
    for iY = 1:numel(measY)
        meas = sprintf('%s vs %s (location-level, %s)', measY(iY).label, ['c' src.key], locNames);
        note = 'fxn_drawCorr: partialcorr with location dummy coding; bootstrap over observers (1e4, seed 2); permutation p (1e4, seed 1)';
        R = corrStats(iY).PearsonR; Rho = corrStats(iY).SpearmanRho;
        comp = sprintf('x: c%s (%s); y: per-location value', src.key, src.units);
        T = [T; crit_row(['2_corr_location' sfx], 'group', meas, comp, ...
            'location-adjusted Pearson r', R(1), R(2), R(3), cfg.CI95, 'two-tailed', R(4), cfg.nSubj, 'r (unitless)', note)]; %#ok<AGROW>
        T = [T; crit_row(['2_corr_location' sfx], 'group', meas, comp, ...
            'location-adjusted Spearman rho', Rho(1), Rho(2), Rho(3), cfg.CI95, 'two-tailed', Rho(4), cfg.nSubj, 'rho (unitless)', note)]; %#ok<AGROW>
    end

    R2(iSrc).key = src.key; R2(iSrc).A = A; R2(iSrc).res = res; %#ok<SAGROW>
    R2(iSrc).xv = xv; R2(iSrc).corrStats = corrStats;
    fprintf('Analysis 2 (%s) done: %s\n', src.tex, fileFig);
end
T_crit2 = T;
save(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2', 'R2', 'measY');
fprintf('Analysis 2 done.\n');
