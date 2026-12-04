function PLoS_sim3_plotStats()
%PLoS_sim3_plotStats  Figures and statistics for the PLoS reviewer simulation.
%
% Reads Outputs/PLoS_PFsim_<subj>.mat and writes:
%   Figures/PLoS_Fig_PFslopes.png   No Nmul model (B2), fitted template, 5 locations:
%                                   (A) predicted p(yes) vs contrast, solid with / dashed without external noise
%                                   (B) Weibull slope beta of p(yes): 10 bars (location x external noise),
%                                       grey dots = individual observers
%   Outputs/PLoS_PFsim_summary.mat  per-observer summaries (p(yes) and 2AFC slopes)
%   Outputs/PLoS_PFsim_table.csv    one row per observer x location x model variant (all 32)
%   Outputs/PLoS_PFsim_stats.txt    group statistics
%
% Slopes: the primary slope is the Weibull beta fitted to p(yes) vs contrast,
% with the lower asymptote fixed at the predicted false-alarm rate. The
% Weibull beta of 2AFC-equivalent pC is kept for comparison with the 2AFC
% literature (Baker & Meese, 2012; PLoS_sim4_BM2012overlay).
%
% Per observer x location: median over resampling iterations. Per observer
% (all locations): for each iteration, beta is averaged across the 5
% locations; the estimate is the median across iterations, 95% CI the
% 2.5/97.5 percentiles.

cfg = PLoS_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.codeDir, 'fxn'));
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

nS = numel(cfg.subjList); nCond = numel(cfg.conds); nL = numel(cfg.locs);
R = cell(1, nS);
for iS = 1:nS
    S = load(fullfile(cfg.outDir, sprintf('PLoS_PFsim_%s.mat', cfg.subjList{iS})), 'res');
    R{iS} = S.res;
end
cst = R{1}.cst; nC = numel(cst);
condNames = {cfg.conds.name};
namesLoc = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'};
% Location colours as in the manuscript (Codes/fxn_analysis_RC_v2/SX_RC1_setting.m, colors_comb).
colLoc = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];

% ---------- Per-observer summaries ----------
% masked beta: nL x nIt, failed fits (threshold not bracketed) -> NaN
getB = @(r, fld, okf, iC) subsasgn(squeeze(r.(fld)(iC, :, :)), substruct('()', {~squeeze(r.(okf)(iC, :, :))}), nan);
[betaSubj, betaSubj2AFC, kSubj, alphaSubj, okFrac, okFrac2AFC, pFASubj] = deal(nan(nCond, nS));
betaCI = nan(nCond, nS, 2);
[betaSubjLoc, betaSubjLoc2AFC, alphaSubjLoc, pFASubjLoc] = deal(nan(nCond, nS, nL));
for iS = 1:nS
    r = R{iS};
    for iC = 1:nCond
        b = getB(r, 'betaYN', 'fitOKYN', iC);
        betaSubjLoc(iC, iS, :) = median(b, 2, 'omitnan');
        bIt = mean(b, 1, 'omitnan');
        betaSubj(iC, iS) = median(bIt, 'omitnan');
        betaCI(iC, iS, :) = prctile(bIt, [2.5, 97.5]);
        b2 = getB(r, 'beta2AFC', 'fitOK2AFC', iC);
        betaSubjLoc2AFC(iC, iS, :) = median(b2, 2, 'omitnan');
        betaSubj2AFC(iC, iS) = median(mean(b2, 1, 'omitnan'), 'omitnan');
        alphaSubjLoc(iC, iS, :) = median(squeeze(r.alphaYN(iC, :, :)), 2, 'omitnan');
        alphaSubj(iC, iS) = median(mean(squeeze(r.alphaYN(iC, :, :)), 1, 'omitnan'), 'omitnan');
        pFASubjLoc(iC, iS, :) = median(squeeze(r.pFA(iC, :, :)), 2, 'omitnan');
        pFASubj(iC, iS) = mean(pFASubjLoc(iC, iS, :), 'omitnan');
        kSubj(iC, iS) = median(mean(squeeze(r.kPow(iC, :, :)), 1, 'omitnan'), 'omitnan');
        okFrac(iC, iS) = mean(r.fitOKYN(iC, :, :), 'all');
        okFrac2AFC(iC, iS) = mean(r.fitOK2AFC(iC, :, :), 'all');
    end
end
save(fullfile(cfg.outDir, 'PLoS_PFsim_summary.mat'), 'betaSubj', 'betaSubjLoc', 'betaCI', 'betaSubj2AFC', ...
    'betaSubjLoc2AFC', 'alphaSubj', 'alphaSubjLoc', 'pFASubj', 'pFASubjLoc', 'kSubj', 'okFrac', 'okFrac2AFC', 'condNames');

% ---------- Table (observer x location x variant) ----------
T = table();
for iS = 1:nS
    r = R{iS};
    for iL = 1:nL
        for iC = 1:nCond
            b = squeeze(r.betaYN(iC, iL, :)); b(~squeeze(r.fitOKYN(iC, iL, :))) = nan;
            b2 = squeeze(r.beta2AFC(iC, iL, :)); b2(~squeeze(r.fitOK2AFC(iC, iL, :))) = nan;
            row = table(string(r.subj), cfg.locs(iL), string(namesLoc{iL}), string(cfg.conds(iC).tag), r.cstSubj(iL), ...
                median(squeeze(r.pFA(iC, iL, :)), 'omitnan'), ...
                median(b, 'omitnan'), prctile(b, 2.5), prctile(b, 97.5), median(squeeze(r.alphaYN(iC, iL, :)), 'omitnan'), ...
                mean(r.fitOKYN(iC, iL, :)), ...
                median(b2, 'omitnan'), prctile(b2, 2.5), prctile(b2, 97.5), median(squeeze(r.alpha2AFC(iC, iL, :)), 'omitnan'), ...
                mean(r.fitOK2AFC(iC, iL, :)), ...
                median(squeeze(r.kPow(iC, iL, :)), 'omitnan'), median(r.dprimePredAtCst(iL, :)), median(r.dprimeObs(iL, :)), ...
                'VariableNames', {'subj', 'loc', 'loc_name', 'model', 'cst_exp', 'pFA_med', ...
                'beta_pyes_med', 'beta_pyes_lo95', 'beta_pyes_hi95', 'alpha_pyes_med', 'fit_ok_pyes_frac', ...
                'beta_2afc_med', 'beta_2afc_lo95', 'beta_2afc_hi95', 'alpha_2afc_med', 'fit_ok_2afc_frac', ...
                'k_dprime_med', 'dprime_pred_at_cst', 'dprime_obs'});
            T = [T; row]; %#ok<AGROW>
        end
    end
end
writetable(T, fullfile(cfg.outDir, 'PLoS_PFsim_table.csv'));

% ---------- Group statistics ----------
NM = cfg.noiseModels; nB = numel(NM);
tmpls = {'fitted', 'ideal'}; exts = [true false];
tmplLbl = {'Fitted template', 'Ideal template'}; extLbl = {'with external noise', 'no external noise'};
ci_ = @(iB, t, e) cfg.condIdx(iB, t, e);
iBfig = 2;                                     % No Nmul: the model reported in the paper
iW = ci_(iBfig, 'fitted', true); iO = ci_(iBfig, 'fitted', false);
msd = @(x) [mean(x, 'omitnan'), std(x, 'omitnan')];
fid = fopen(fullfile(cfg.outDir, 'PLoS_PFsim_stats.txt'), 'w');
pr = @(varargin) cellfun(@(h) fprintf(h, varargin{:}), {1, fid}, 'UniformOutput', false);
pr('PLoS reviewer simulation: predicted psychometric slopes (n = %d observers, L1-L5)\n', nS);
pr('Contrast grid: %d levels, %.3f-%.3f (Michelson); %d trials/level; %d iterations per observer x location\n', ...
    nC, cst(1), cst(end), cfg.nTrials, cfg.nIterUse);
pr('Primary slope: Weibull beta of p(yes) vs contrast; guess rate fixed at the predicted false-alarm rate\n');
pr('  (per observer x location x iteration x variant), lapse = 0. Secondary: Weibull beta of 2AFC pC (guess = 0.5).\n');
pr('Observer x location value = median over iterations; group values = mean (SD) across observers.\n\n');

pr('=== %s model, fitted template (shown in Figures/PLoS_Fig_PFslopes.png) ===\n', NM(iBfig).name);
pr('%-6s | %-24s | %-24s | %-36s\n', '', 'with external noise', 'no external noise', 'beta p(yes): with - without (paired)');
pr('%-6s | %11s %12s | %11s %12s |\n', 'Loc', 'pFA', 'beta p(yes)', 'pFA', 'beta p(yes)');
for iL = 0:nL
    if iL == 0, bw = betaSubj(iW, :)'; bo = betaSubj(iO, :)'; fw = pFASubj(iW, :)'; fo = pFASubj(iO, :)'; nm = 'All';
    else, bw = betaSubjLoc(iW, :, iL)'; bo = betaSubjLoc(iO, :, iL)'; fw = pFASubjLoc(iW, :, iL)'; fo = pFASubjLoc(iO, :, iL)'; nm = namesLoc{iL}; end
    [~, p, ~, st] = ttest(bw, bo);
    pr('%-6s | %.3f (%.3f) %5.2f (%.2f) | %.3f (%.3f) %5.2f (%.2f) | %+.2f, t(%d) = %6.2f, p = %.3g\n', nm, ...
        msd(fw), msd(bw), msd(fo), msd(bo), mean(bw - bo, 'omitnan'), st.df, st.tstat, p);
end
pr('(All = per-iteration mean over L1-L5, then median over iterations.)\n');
pr('Fits with threshold bracketed by the grid: with ext. noise %.0f%%, no ext. noise %.0f%%\n', ...
    100*mean(okFrac(iW, :)), 100*mean(okFrac(iO, :)));
for iE = 1:2
    iC = ci_(iBfig, 'fitted', exts(iE));
    [p, tbl] = anova1(squeeze(betaSubjLoc(iC, :, :)), [], 'off'); %#ok<ASGLU>
    pr('Location effect on beta p(yes), %s (one-way ANOVA over locations, observers as replicates): F = %.2f, p = %.3g\n', ...
        extLbl{iE}, tbl{2, 5}, p);
end

pr('\n=== All variants: beta p(yes) and beta 2AFC (mean (SD) across observers, averaged over L1-L5) ===\n');
pr('%-62s %8s %13s %13s %7s %7s %7s\n', 'Variant', 'pFA', 'beta p(yes)', 'beta 2AFC', 'k (d'')', 'ok yn', 'ok 2afc');
for iC = 1:nCond
    if ~cfg.conds(iC).defined
        pr('%-62s %8s\n', condNames{iC}, 'no slope'); continue
    end
    pr('%-62s %8.3f %6.2f (%.2f) %6.2f (%.2f) %7.2f %6.0f%% %6.0f%%\n', condNames{iC}, mean(pFASubj(iC, :)), ...
        msd(betaSubj(iC, :)), msd(betaSubj2AFC(iC, :)), mean(kSubj(iC, :), 'omitnan'), ...
        100*mean(okFrac(iC, :)), 100*mean(okFrac2AFC(iC, :)));
end

pr('\nEffect of external noise on beta p(yes) (with - without), paired across observers:\n');
for iT = 1:2
    for iB = 1:nB
        a = ci_(iB, tmpls{iT}, true); b = ci_(iB, tmpls{iT}, false);
        if ~cfg.conds(b).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-16s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', tmplLbl{iT}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end
pr('\nEffect of template on beta p(yes) (ideal - fitted), paired across observers:\n');
for iE = 1:2
    for iB = 1:nB
        a = ci_(iB, 'ideal', exts(iE)); b = ci_(iB, 'fitted', exts(iE));
        if ~cfg.conds(a).defined, continue; end
        [~, p, ~, st] = ttest(betaSubj(a, :), betaSubj(b, :));
        pr('  %-20s %-18s: %+.2f, t(%d) = %6.2f, p = %.3g\n', extLbl{iE}, NM(iB).name, ...
            mean(betaSubj(a, :) - betaSubj(b, :)), st.df, st.tstat, p);
    end
end

pr('\n=== Comparison with the 2AFC literature (uses the 2AFC beta, not the p(yes) beta) ===\n');
pr('Baker & Meese (2012), 18 studies, geometric mean: without noise %.2f, with noise %.2f\n', cfg.BM2012.geoMean);
for iE = 1:2
    iC = ci_(iBfig, 'fitted', exts(iE));
    pr('%s, fitted template, %s: beta 2AFC = %.2f (%.2f)\n', NM(iBfig).name, extLbl{iE}, msd(betaSubj2AFC(iC, :)));
    for ref = [1.3, 2, 3, 4]
        [~, p, ~, st] = ttest(betaSubj2AFC(iC, :), ref);
        pr('  vs %.1f: t(%d) = %.2f, p = %.3g\n', ref, st.df, st.tstat, p);
    end
end

% Validation summaries
cE = cellfun(@(r) r.val.corrEprs, R, 'UniformOutput', false); cE = [cE{:}];
cA = cellfun(@(r) r.val.corrEabs, R, 'UniformOutput', false); cA = [cA{:}];
rA = cellfun(@(r) r.val.ratioEabs, R, 'UniformOutput', false); rA = [rA{:}];
rP = cellfun(@(r) r.val.ratioEprs, R, 'UniformOutput', false); rP = [rP{:}];
sR = cellfun(@(r) median(r.val.scaleRatio, 2)', R, 'UniformOutput', false); sR = [sR{:}];
dPred = cellfun(@(r) median(r.dprimePredAtCst, 2)', R, 'UniformOutput', false); dPred = [dPred{:}];
dObs  = cellfun(@(r) median(r.dprimeObs, 2)', R, 'UniformOutput', false); dObs = [dObs{:}];
pr('\nValidation (observer x location, n = %d):\n', numel(cE));
pr('  Channel-energy profile corr. sim vs real, signal absent: median %.3f (min %.3f)\n', median(cA), min(cA));
pr('  Signal-increment profile corr. sim vs real:            median %.3f (min %.3f)\n', median(cE), min(cE));
pr('  Mean energy ratio sim/real, absent: median %.3f; signal increment: median %.3f\n', median(rA), median(rP));
pr('  SD(template . real energy) / saved DV_scaleFactor: median %.3f\n', median(sR));
pr('  d'' at the observer''s contrast (full model): predicted %.2f +/- %.2f vs observed %.2f +/- %.2f (r = %.2f)\n', ...
    mean(dPred), std(dPred), mean(dObs), std(dObs), corr(dPred(:), dObs(:)));
pr('  Max fraction of clipped pixels on the grid: %.3f (at c = %.2f)\n', max(R{1}.fracClip), cst(end));
fclose(fid);

% ---------- Figure: No Nmul, fitted template, 5 locations ----------
fsAx = 34; fsLab = 38; fsTitle = 38; fsLeg = 30; fsPanel = 53;
ink = [.15 .15 .15]; gridC = [.88 .88 .88];
lsty = {'-', '--'};
fig = figure('Color', 'w', 'Position', [50 50 2500 1080], 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica');
styleAx = @(ax) set(ax, 'Box', 'off', 'TickDir', 'out', 'TickLength', [.012 .012], 'LineWidth', 1.3, ...
    'FontSize', fsAx, 'XColor', ink, 'YColor', ink, 'YGrid', 'on', 'GridColor', gridC, 'GridAlpha', 1, ...
    'GridLineStyle', '-', 'Layer', 'bottom');
panelLetter = @(ax, s) text(ax, -0.15, 1.02, s, 'Units', 'normalized', 'FontSize', fsPanel, ...
    'FontWeight', 'bold', 'Color', ink, 'VerticalAlignment', 'bottom');

% (A) p(yes) vs contrast: group mean (line) +/- 1 SEM across observers (band)
ax = axes(fig, 'Position', [0.08 0.13 0.38 0.78]); hold(ax, 'on');
pyObs = @(iC, iL) cell2mat(cellfun(@(r) reshape(median(r.pYes(iC, iL, :, :), 3), 1, []), R', 'UniformOutput', false)); % nS x nC
for iE = [2 1]                      % without-noise curves first, with-noise on top
    iC = ci_(iBfig, 'fitted', exts(iE));
    for iL = 1:nL
        py = pyObs(iC, iL); m = mean(py, 1); se = std(py, 0, 1) / sqrt(nS);
        fill(ax, [cst fliplr(cst)], [m - se, fliplr(m + se)], colLoc(iL, :), 'FaceAlpha', 0.12, ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, cst, m, lsty{iE}, 'Color', colLoc(iL, :), 'LineWidth', 3.2);
    end
end
hS = plot(ax, nan, nan, '-', 'Color', ink, 'LineWidth', 3.2);
hD = plot(ax, nan, nan, '--', 'Color', ink, 'LineWidth', 3.2);
xt = [0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1];
xtl = compose('%g', xt); xtl(~ismember(xt, [0.05 0.1 0.2 0.5 1])) = {''};   % unlabeled ticks: labels would collide
styleAx(ax);
set(ax, 'XScale', 'log', 'XLim', [0.047 1.06], 'XTick', xt, 'XTickLabel', xtl, 'XMinorTick', 'off', ...
    'XTickLabelRotation', 0, 'YLim', [0 1], 'YTick', 0:0.2:1);
xlabel(ax, 'Gabor contrast (Michelson)', 'FontSize', fsLab, 'Color', ink);
ylabel(ax, 'Predicted p("yes") (proportion of trials)', 'FontSize', fsLab, 'Color', ink);
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = -0.105;
title(ax, sprintf('Psychometric functions, %s model', NM(iBfig).name), 'FontWeight', 'normal', ...
    'FontSize', fsTitle, 'Color', ink);
panelLetter(ax, 'A');
legend(ax, [hS hD], {'with external noise', 'without external noise'}, 'Location', 'northwest', ...
    'Box', 'off', 'FontSize', fsLeg, 'TextColor', ink);
p = ax.Position;     % location key as a visual-field diagram (inset, lower right)
plos_locLegend(fig, [p(1)+0.555*p(3), p(2)+0.02*p(4), 0.45*p(3), 0.47*p(4)], colLoc, namesLoc, 36, 22, 3);

% (B) Weibull beta of p(yes): 10 bars, grey dots = individual observers (joined within location)
ax = axes(fig, 'Position', [0.595 0.13 0.39 0.78]); hold(ax, 'on');
bw = 0.32; dx = 0.19;          % observer dots sit at the bar centre (no jitter)
allB = [];
for iL = 1:nL
    xD = nan(nS, 2); bD = nan(nS, 2);
    for iE = 1:2
        iC = ci_(iBfig, 'fitted', exts(iE));
        x0 = iL + (2*iE - 3) * dx;
        b = squeeze(betaSubjLoc(iC, :, iL)); allB = [allB b]; %#ok<AGROW>
        if iE == 1
            bar(ax, x0, mean(b, 'omitnan'), bw, 'FaceColor', colLoc(iL, :), 'FaceAlpha', 0.35, ...
                'EdgeColor', colLoc(iL, :), 'LineStyle', '-', 'LineWidth', 2.8);
        else
            bar(ax, x0, mean(b, 'omitnan'), bw, 'FaceColor', 'w', 'EdgeColor', colLoc(iL, :), ...
                'LineStyle', '--', 'LineWidth', 2.8);
        end
        xD(:, iE) = x0; bD(:, iE) = b(:);
    end
    % each observer: thin line joining its with / without external-noise dots
    plot(ax, xD', bD', '-', 'Color', [.45 .45 .45 .45], 'LineWidth', 1);
    plot(ax, xD(:), bD(:), 'o', 'MarkerSize', 8, 'MarkerFaceColor', [.42 .42 .42], ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.7);
end
hW = bar(ax, nan, nan, 'FaceColor', [.75 .75 .75], 'EdgeColor', ink, 'LineStyle', '-', 'LineWidth', 2.5);
hO = bar(ax, nan, nan, 'FaceColor', 'w', 'EdgeColor', ink, 'LineStyle', '--', 'LineWidth', 2.5);
hI = plot(ax, nan, nan, 'o-', 'MarkerSize', 9, 'MarkerFaceColor', [.42 .42 .42], 'MarkerEdgeColor', 'w', ...
    'Color', [.6 .6 .6], 'LineWidth', 1);
tick = arrayfun(@(i) sprintf('\\color[rgb]{%g,%g,%g}%s', colLoc(i, :), namesLoc{i}), 1:nL, 'UniformOutput', false);
yMax = ceil(max(allB) * 1.05 * 2) / 2;
styleAx(ax);
set(ax, 'XTick', 1:nL, 'XTickLabel', tick, 'TickLabelInterpreter', 'tex', 'XLim', [0.45 nL+0.55], ...
    'YLim', [0 yMax], 'YTick', linspace(0, yMax, 6), 'XGrid', 'off');   % 6 ticks, as in panel A
ax.XAxis.TickLength = [0 0];
xlabel(ax, 'Location', 'FontSize', fsLab, 'Color', ink);
ylabel(ax, 'Weibull slope \beta of p("yes") (unitless)', 'FontSize', fsLab, 'Color', ink);
ax.YLabel.Units = 'normalized'; ax.YLabel.Position(1) = -0.105;
title(ax, 'Psychometric slopes', 'FontWeight', 'normal', 'FontSize', fsTitle, 'Color', ink);
panelLetter(ax, 'B');
legend(ax, [hW hO hI], {'with external noise (group mean)', 'without external noise (group mean)', 'individual observer'}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', fsLeg, 'TextColor', ink);
exportgraphics(fig, fullfile(cfg.figDir, 'PLoS_Fig_PFslopes.png'), 'Resolution', 200);
close(fig);

fprintf('Figures and stats written to %s and %s\n', cfg.figDir, cfg.outDir);
end
