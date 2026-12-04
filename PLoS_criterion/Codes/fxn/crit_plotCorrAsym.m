function [corrStats, res] = crit_plotCorrAsym(cfg, res, A, measY, fileOut, xv, Lc)
%crit_plotCorrAsym  Analysis 2 figure.
%
% Optional top row (when Lc is given): location-level correlations drawn by
% the paper's own fxn_drawCorr (as in the paper's CS-vs-gain and
% CS-vs-additive-noise figures): one dot per observer x location (HM, LVM,
% UVM, location colours), per-location fits with 68% bootstrap bands
% (white lines), overall fit (black) with its band, and the
% location-adjusted Pearson r (partialcorr with location dummies), its
% 95% bootstrap CI and permutation p. x = criterion c (z units).
% Each panel is drawn by fxn_drawCorr in its own figure and its axes are
% copied into this figure, then fonts are resized to match.
%
% Rows below: asymmetry correlations in the paper's fxn_drawCorrAsym style
% (HVA, VMA): black observer dots with 68% bars across resampling
% iterations, open square = group mean (68% bootstrap interval), grey
% least-squares line and 68% bootstrap band, dashed zero lines, rho
% interval and permutation p in the lower-left corner.
% Columns: contrast sensitivity, orientation gain, additive internal noise.
%
% Inputs
%   xv : one element of crit_xVersions() (x-axis label of the asymmetry rows)
%   Lc : output of crit_loadLocValues (omit for asymmetry rows only)
% Tails of the asymmetry rows (paper's rule, SX_analysis5_NOM_trialWise
% section 11): for each column, if the location-level (top-row) Pearson
% permutation p < .05, the HVA and VMA correlations are one-tailed with 90%
% CIs (p = min of the left- and right-tailed p, as fxn_drawCorrAsym prints);
% otherwise two-tailed with 95% CIs (as passed in res).
%
% Output
%   corrStats(iY): PearsonR, SpearmanRho as returned by fxn_drawCorr
%                  ([observed, CI lower, CI upper, permutation p]); empty if no Lc
%   res          : asymmetry statistics after the tail rule (S.tail, S.CI_level updated)

if nargin < 6 || isempty(xv)
    xAll_ = crit_xVersions(nan); xv = xAll_(1);
end
hasTop = nargin >= 7 && ~isempty(Lc);

%% Style (scaled from the paper's 'paper' settings for a multi-panel grid)
wd_ref     = 3;     % dashed zero lines
wd_border  = 3;     % axes and markers
fsz_ticks  = 34;
fsz_label  = 38;
sz_marker  = 20;
sz_text    = 38;    % statistics text
CI68 = 0.68;
grey = ones(1,3)*.4;

nAsym = numel(A); nY = numel(measY);
nRows = nAsym + hasTop;
% Manual panel layout in pixels (converted to normalized units). Panels are
% square; the figure grows with the number of columns and rows.
wPanel = 510; wGap = 265; wLeft = 265; wRight = 100;     % horizontal (gaps hold y-labels)
hPanel = wPanel; hGap = 170; hTop = 70; hBottom = 150;   % hTop leaves room for axis exponents (e.g. x10^-3)   % vertical (gaps hold x-labels)
wFig = wLeft + nY*wPanel + (nY - 1)*wGap + wRight;
hFig = hTop + nRows*hPanel + (nRows - 1)*hGap + hBottom;
fig = figure('Position', [50 50 wFig hFig], 'Color', 'w', 'Visible', cfg.figVisible);
mL = wLeft/wFig; wAx = wPanel/wFig; gapX = wGap/wFig;
mT = hTop/hFig; hAx = hPanel/hFig; gapY = hGap/hFig;
fxn_pos = @(iRow, iCol) [mL + (iCol - 1)*(wAx + gapX), 1 - mT - iRow*hAx - (iRow - 1)*gapY, wAx, hAx];
fxn_twoLines = @(s) local_twoLines(s);

%% Top row: location-level correlations (fxn_drawCorr)
corrStats = struct('PearsonR', {}, 'SpearmanRho', {});
if hasTop
    nIter = size(Lc.gain, 3);
    colorsLoc = cfg.colors_comb(Lc.locs, :);
    markers_allSubj = repmat({'o'}, 1, cfg.nSubj);
    if ndims(Lc.crit) == 3                                      % c_NOM: one value per iteration
        X = Lc.crit;
    else                                                        % c_SDT: one value per observer x location
        X = repmat(Lc.crit, [1, 1, nIter]);                     % [nSubj x nLoc x nIter]
    end
    xMed = Y_med_local(X);                                      % plotted x (medians across iterations)
    yLabelTop = {measY.labelTop};
    for iY = 1:nY
        Y = Lc.(measY(iY).field);
        if ndims(Y) == 2, Y = repmat(Y, [1, 1, nIter]); end    %#ok<ISMAT>
        % Same call as SX_analysis5_NOM_trialWise (flag_UseRUseRho_corr = 'useR', no centering, no per-point CI)
        [PearsonR, SpearmanRho] = fxn_drawCorr(X, Y, colorsLoc, 'useR', [], [], [], [], 0, 0, 0, '', ...
            markers_allSubj, nIter, 'paper');
        corrStats(iY).PearsonR = PearsonR; corrStats(iY).SpearmanRho = SpearmanRho; %#ok<AGROW>
        figSrc = gcf; axSrc = findobj(figSrc, 'Type', 'axes');
        ax = copyobj(axSrc(1), fig);
        close(figSrc);
        set(ax, 'Units', 'normalized', 'Position', fxn_pos(1, iY));
        axis(ax, 'square');
        title(ax, '');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top');
        % Same marker size as the rows below
        set(findobj(ax, 'Type', 'line', 'Marker', 'o'), 'MarkerSize', sz_marker);
        % Statistics text: same values as fxn_drawCorr prints (location-adjusted r, 95% CI, p),
        % laid out like the rows below (two lines, lower left)
        delete(findobj(ax, 'Type', 'text'));
        str = sprintf('$r_{95}=[%+.2f, %+.2f]$\n$p=%.3f$', PearsonR(2), PearsonR(3), PearsonR(4));
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
        % Headroom at the bottom for the text (as in the rows below)
        yAll = Y_med_local(Y);
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xr = max(xMed) - min(xMed);
        xlim(ax, [min(xMed) - 0.10*xr, max(xMed) + 0.10*xr]);
        set(ax, 'XTickMode', 'auto', 'YTickMode', 'auto', 'XTickLabelMode', 'auto', 'YTickLabelMode', 'auto');
        % About 4 x ticks so labels do not collide at this font size
        xl = xlim(ax); steps = [0.1 0.2 0.25 0.4 0.5 1 2 2.5 5];
        stepX = steps(find(steps >= diff(xl)/4.5, 1, 'first'));
        xticks(ax, ceil(xl(1)/stepX)*stepX : stepX : floor(xl(2)/stepX)*stepX);
        xlabel(ax, xv.xlabelTop, 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(yLabelTop{iY}), 'FontSize', fsz_label);
    end
end

%% Tail rule: one-tailed (90% CI) where the location-level correlation is significant
if hasTop
    for iY = 1:nY
        if corrStats(iY).PearsonR(4) < 0.05
            for iAsym = 1:nAsym
                S0 = res(iAsym, iY).S;
                % Same per-observer medians as before; only the CI level and tail change
                S1 = crit_corrAsymStats(S0.x_med(:)', S0.y_med(:)', cfg.CI90, 'min', cfg);
                S0.rho_bootMed = S1.rho_bootMed; S0.rho_lb = S1.rho_lb; S0.rho_ub = S1.rho_ub;
                S0.p = S1.p; S0.tail = 'min'; S0.CI_level = cfg.CI90;
                res(iAsym, iY).S = S0;
            end
        end
    end
end

%% Asymmetry rows (fxn_drawCorrAsym style)
for iAsym = 1:nAsym
    nm = A(iAsym).name;
    iRow = iAsym + hasTop;
    for iY = 1:nY
        S = res(iAsym, iY).S;
        x = S.x_med(:); y = S.y_med(:);
        ax = axes(fig, 'Position', fxn_pos(iRow, iY)); hold(ax, 'on'); box(ax, 'on');

        % Bootstrap over observers: group mean and regression band (same RNG as the paper)
        rng(cfg.seedBoot, 'twister');
        ind_allBoot = randi(cfg.nSubj, [cfg.nBoot, cfg.nSubj]);
        x_lm = linspace(min(x), max(x), 200);
        gx = nan(cfg.nBoot,1); gy = nan(cfg.nBoot,1); yfit = nan(cfg.nBoot, numel(x_lm));
        for iBoot = 1:cfg.nBoot
            ii = ind_allBoot(iBoot, :);
            gx(iBoot) = mean(x(ii), 'omitnan'); gy(iBoot) = mean(y(ii), 'omitnan');
            if numel(unique(x(ii))) >= 2
                yfit(iBoot, :) = polyval(polyfit(x(ii), y(ii), 1), x_lm);
            end
        end
        [gx_med, ~, ~, gx_neg, gx_pos] = getCI(gx, 1, 1, CI68);
        [gy_med, ~, ~, gy_neg, gy_pos] = getCI(gy, 1, 1, CI68);
        [~, yfit_lb, yfit_ub] = getCI(yfit, 1, 1, CI68);
        yfit_med = polyval(polyfit(x, y, 1), x_lm);

        % Regression band and line
        patch(ax, [x_lm fliplr(x_lm)], [yfit_lb fliplr(yfit_ub)], ones(1,3)*.6, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.20);
        plot(ax, x_lm, yfit_med, '-', 'Color', grey, 'LineWidth', wd_border*1.5);

        % Zero lines
        xline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');
        yline(ax, 0, '--', 'Color', ones(1,3)/2, 'LineWidth', wd_ref, 'HandleVisibility', 'off');

        % Observers: 68% interval across resampling iterations (y only; criterion has one value per observer)
        hasBars = any(S.y_ub68 - S.y_lb68 > 0);
        if hasBars
            errorbar(ax, x, y, y - S.y_lb68, S.y_ub68 - y, '.', 'Color', 'k', ...
                'LineWidth', wd_border/1.5, 'CapSize', 0);
        end
        plot(ax, x, y, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', ...
            'MarkerSize', sz_marker, 'LineWidth', wd_border/2);

        % Group mean
        errorbar(ax, gx_med, gy_med, gx_neg, gx_pos, 'horizontal', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        errorbar(ax, gx_med, gy_med, gy_neg, gy_pos, 'vertical', 'k.', 'LineWidth', wd_border*2, 'CapSize', 0, 'HandleVisibility', 'off');
        plot(ax, gx_med, gy_med, 's', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', ...
            'LineWidth', wd_border*1.2, 'MarkerSize', sz_marker);

        % Limits with headroom for the rho/p text at the bottom
        if hasBars, yAll = [S.y_lb68; S.y_ub68; 0]; else, yAll = [y; 0]; end
        yr = max(yAll) - min(yAll);
        ylim(ax, [min(yAll) - 0.45*yr, max(yAll) + 0.10*yr]);
        xAll = [x; 0]; xr = max(xAll) - min(xAll);
        xlim(ax, [min(xAll) - 0.10*xr, max(xAll) + 0.10*xr]);

        axis(ax, 'square');
        set(ax, 'FontSize', fsz_ticks, 'LineWidth', wd_border, 'Layer', 'top');
        % x-label: name and units only (definitions are in the README and the CSV)
        xlabel(ax, sprintf(xv.xlabel1, nm), 'FontSize', fsz_label);
        ylabel(ax, fxn_twoLines(sprintf('%s of %s (%%)', nm, measY(iY).label)), 'FontSize', fsz_label);

        % rho interval and permutation p (two-tailed, 95%)
        str = sprintf('$\\rho_{%.0f}=[%+.2f, %+.2f]$\n$p=%.3f$', S.CI_level*100, S.rho_lb, S.rho_ub, S.p);
        text(ax, 0.04, 0.03, str, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
            'VerticalAlignment', 'bottom', 'FontSize', sz_text, 'Interpreter', 'latex', ...
            'BackgroundColor', 'w', 'EdgeColor', 'none');
    end
end
exportgraphics(fig, fileOut, 'Resolution', 200);
close(fig);
end

function v = Y_med_local(Y)
% Per-observer x location medians across iterations (the plotted points), as a vector
v = reshape(median(Y, 3, 'omitnan'), [], 1);
end

function c = local_twoLines(s)
% Split a label into two lines at the word boundary nearest the middle
w = strsplit(s);
n1 = ceil(numel(w) / 2);
c = {strjoin(w(1:n1), ' '), strjoin(w(n1+1:end), ' ')};
end
