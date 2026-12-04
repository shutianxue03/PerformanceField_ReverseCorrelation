%% PLoS_crit0_checkHelper
% Check that crit_corrAsymStats.m gives the same Spearman statistics as the
% paper's fxn_drawCorrAsym.m (which only plots). Uses the paper's
% CS HVA vs orientation-gain HVA correlation (one-tailed, 90% CI) and the
% CS VMA vs gain VMA correlation. The check compares the formatted
% Spearman line of the figure title with the helper's output.

cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));
set(0, 'DefaultFigureVisible', cfg.figVisible);

A = crit_loadAsym(cfg);
nIter = size(A(1).gain, 1);
markers_allSubj = repmat({'o'}, 1, cfg.nSubj);

fid = fopen(fullfile(cfg.outDir, 'PLoS_crit0_checkHelper_log.txt'), 'w');
allOK = true;
for iAsym = 1:numel(A)
    X = repmat(A(iAsym).CS, nIter, 1);
    Y = A(iAsym).gain;
    for flag_CIrange = [1, 0]
        CI_level = 0.90 * flag_CIrange + 0.95 * (1 - flag_CIrange);

        fxn_drawCorrAsym(X, Y, cfg.colors_comb([A(iAsym).locA, A(iAsym).locB], :), 'useRho', flag_CIrange, ...
            nan, nan, nan, nan, 0, 0, sprintf('check %s', A(iAsym).name), markers_allSubj, 'paper');
        str_title = get(get(gca, 'Title'), 'String');
        if iscell(str_title), str_title = strjoin(str_title, newline); end
        close(gcf);

        S = crit_corrAsymStats(X, Y, CI_level, 'both', cfg);
        str_mine = sprintf('\\rho=%.2f [%.2f, %.2f], p(L/2/R)=[%.3f, %.3f, %.3f]', ...
            S.rho_bootMed, S.rho_lb, S.rho_ub, S.p_L, S.p_2, S.p_R);
        ok = contains(str_title, str_mine);
        allOK = allOK && ok;
        fprintf(fid, '%s CS vs gain, CI=%.0f%%: helper "%s" -> match=%d\n', A(iAsym).name, CI_level*100, str_mine, ok);
        fprintf('%s CS vs gain, CI=%.0f%%: helper "%s" -> match=%d\n', A(iAsym).name, CI_level*100, str_mine, ok);
        if ~ok, fprintf(fid, '   fxn_drawCorrAsym title:\n%s\n', str_title); end
    end
end
fclose(fid);
assert(allOK, 'crit_corrAsymStats does not reproduce fxn_drawCorrAsym. See PLoS_crit0_checkHelper_log.txt');
fprintf('crit_corrAsymStats reproduces fxn_drawCorrAsym.\n');
