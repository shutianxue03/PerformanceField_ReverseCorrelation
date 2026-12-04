function PLoS_ORIxIN_corrAsym()
%PLoS_ORIxIN_corrAsym  Subject-by-subject correlations between additive
% internal noise (Nadd) and orientation-tuning gain (ORI gain).
%
% 1) corr      : raw Nadd vs raw ORI gain, observers x locations (L6 = HM,
%                L5 = LVM, L3 = UVM), drawn with fxn_drawCorr.m exactly as the
%                Corr/ figures of SX_analysis5_NOM_trialWise.m (pooled, location-
%                adjusted and per-location r / rho, permutation p, bootstrap CI).
%                -> Figures/n12_B2_L653_corr_Nadd_vs_ORIgain.png
% 2) corrAsym  : asymmetry of Nadd vs asymmetry of ORI gain (below).
%                -> Figures/n12_B2_L<pair>_corrAsym_Nadd_vs_ORIgain.png
%
% Asymmetry correlation: for each location pair (HVA: L6 vs L7, VMA: L5 vs L3, EE: L1 vs L8):
%   x = asymmetry of additive internal noise, Nadd
%       noise model B2 ('No Nmul', the model reported in the paper),
%       RC-derived template (A1): params_allCond(1, 2, loc, subj, iter, 1)
%   y = asymmetry of orientation-tuning gain
%       family 10 ({gain, kappa, baseline}), parameter 1 = gain, template
%       set (dataset 1): margParams_ORI_allCond(1, 1, loc, subj, iter, 1, 1)
%       (identical for every noise model B, as the tuning is fitted to the template)
%   asymmetry = (loc1 - loc2) / (loc1 + loc2), plotted in %.
% Drawn with Codes/XueLandyCarrasco/fxn_drawCorrAsym.m, exactly as the
% CorrAsym figures of SX_analysis5_NOM_trialWise.m: one point per observer
% (median over the 1000 resampling iterations, 68% CI bars), correlation on
% the medians with a permutation p-value and a bootstrap CI over observers.
% No directional hypothesis was set in advance, so the test is two-tailed
% (flag_CIrange = 0 -> 95% CI). Correlation type: Spearman's rho
% (flag_UseRUseRho_corrAsym = 'useRho', as in SX_analysis5_NOM_trialWise.m).
%
% Input : Outputs/NOM_Trialwise_n12/n12_n1000.mat (compiled by SX_analysis5_NOM_trialWise.m)
% Output: PLoS_ORIxIN/Figures/ (PNG only)

codeDir  = fileparts(mfilename('fullpath'));           % .../PF_RC/PLoS_ORIxIN/Codes
outRoot  = fileparts(codeDir);                         % .../PF_RC/PLoS_ORIxIN
projRoot = fileparts(outRoot);                         % .../PF_RC
codesDir = fullfile(projRoot, 'Codes');
figDir   = fullfile(outRoot, 'Figures');
outDir   = fullfile(outRoot, 'Outputs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(genpath(codesDir));
set(0, 'DefaultFigureVisible', 'off');

% Settings shared with SX_analysis5_NOM_trialWise.m
oldDir = pwd; cd(codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb
iModelA = 1;                     % RC-derived template
iModelB_noise = 2;               % No Nmul: [Nadd, Nshared, criterion]
iNadd = 1;                       % Nadd is parameter 1 of B2
iModelB_tuning = 1;              % tuning params do not depend on B (checked: B1 == B2)
iDataset = 1;                    % template set (iDataset_plotRC in the main script)
iGain = 1;                       % family 10: {gain, kappa, baseline}
iLocGroups_all = {[6,7], [5,3], [1,8]};
flag_UseRUseRho_corrAsym = 'useRho';
flag_CIrange = 0;                % two-tailed, 95% CI
flag_plotIdvdCI = 1;
flag_plotUnikSymbol = 0;
flag_plotPurpose = 'paper';
sz_label = 55; sz_labelOffset = 0.01; sz_axOffset = 0.05;
x_ticks = linspace(-50, 50, 5);   % as the Nadd axis of CorrAsym/CS_NOMparams
y_ticks = linspace(-100, 100, 5); % as the tuning-parameter axis of CorrAsym/CS_tunParam

S = load(fullfile(projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat'), ...
    'params_allCond', 'margParams_ORI_allCond', 'markers_allSubj');
nSubj = numel(S.markers_allSubj);

%% 1) corr: raw Nadd vs raw ORI gain (as Corr/ in SX_analysis5_NOM_trialWise.m)
iLocCorr_all = [6, 5, 3];        % iLocSingle_allSets in the main script
flag_UseRUseRho_corr = 'useR';
X = squeeze(S.params_allCond(iModelA, iModelB_noise, iLocCorr_all, :, :, iNadd));                  % nLoc x nSubj x nIter
Y = squeeze(S.margParams_ORI_allCond(iModelA, iModelB_tuning, iLocCorr_all, :, :, iDataset, iGain)); % nLoc x nSubj x nIter
nIter = size(X, 3);
mX = median(X, 3); mY = median(Y, 3);
fprintf('corr: observer medians Nadd [%.2f, %.2f], ORI gain [%.4f, %.4f]\n', min(mX(:)), max(mX(:)), min(mY(:)), max(mY(:)));
gainScale = 1e3;                     % plot ORI gain in units of 1e-3
x_ticksC = 1:0.5:2.5;
y_ticksC = 0:4:16;
str_title = sprintf('n=%d, nIter=%d B%d Additive noise vs. ORI gain [L%s]', nSubj, nIter, iModelB_noise, strjoin(string(iLocCorr_all), ''));
%----------------------------%
[PearsonR, SpearmanRho] = fxn_drawCorr(X, Y*gainScale, colors_comb(iLocCorr_all, :), flag_UseRUseRho_corr, x_ticksC, y_ticksC, ...
    x_ticksC, y_ticksC, 0, 0, flag_plotUnikSymbol, str_title, S.markers_allSubj, nIter, flag_plotPurpose); %#ok<ASGLU>
%----------------------------%
fig = gcf; ax = gca;
% axis ranges: a little margin around the data (fxn_drawCorr clips the axes to the outer ticks)
xlim(ax, [0.8 2.6]); ylim(ax, [-0.6 17.5]);
set(ax, 'TickDir', 'out', 'Box', 'off', 'TickLength', [0.015 0.015]);
xlabel('Additive noise (SD of DV)', 'FontSize', 0.8*sz_label);
ylabel('ORI gain (\times10^{-3}, a.u.)', 'FontSize', 0.8*sz_label);
% stats line: move to the top (it overlapped the lowest point) and print p < .001 instead of p = 0.000
hT = findobj(ax, 'Type', 'text', 'Interpreter', 'latex');
pp = PearsonR(4); if pp < 0.001, pStr = 'p<0.001'; else, pStr = sprintf('p=%.3f', pp); end
set(hT, 'String', sprintf('$r_{95}=[%+.2f, %+.2f],\\ %s$', PearsonR(2), PearsonR(3), pStr), ...
    'Position', [0.5 0.985 0], 'VerticalAlignment', 'top');
title(ax, '');   % the statistics printed by fxn_drawCorr are saved in Outputs/
adjustLabels(ax, 0.02, sz_axOffset);
saveAndCloseFigure(fig, fullfile(figDir, sprintf('n%d_B%d_L%s_corr_Nadd_vs_ORIgain.png', nSubj, iModelB_noise, strjoin(string(iLocCorr_all), ''))));
save(fullfile(outDir, sprintf('n%d_B%d_L%s_corr_Nadd_vs_ORIgain_stats.mat', nSubj, iModelB_noise, strjoin(string(iLocCorr_all), ''))), 'PearsonR', 'SpearmanRho');

%% 2) corrAsym: asymmetry of Nadd vs asymmetry of ORI gain
asym = @(v) squeeze((v(1, :, :) - v(2, :, :)) ./ (v(1, :, :) + v(2, :, :)));   % 2 x nSubj x nIter -> nSubj x nIter

for iGroup = 1:numel(iLocGroups_all)
    iLocPair = iLocGroups_all{iGroup};
    switch iLocPair(1)
        case 1, nameAsym = 'EE';
        case 6, nameAsym = 'HVA';
        case 5, nameAsym = 'VMA';
    end
    Nadd = squeeze(S.params_allCond(iModelA, iModelB_noise, iLocPair, :, :, iNadd));                 % 2 x nSubj x nIter
    gain = squeeze(S.margParams_ORI_allCond(iModelA, iModelB_tuning, iLocPair, :, :, iDataset, iGain)); % 2 x nSubj x nIter
    asymX = asym(Nadd); asymY = asym(gain);
    nIter = size(asymX, 2);
    fprintf('%s (L%d vs L%d): median Nadd asym %.1f%%, median ORI gain asym %.1f%%; range x [%.0f, %.0f]%%, y [%.0f, %.0f]%%\n', ...
        nameAsym, iLocPair, 100*median(asymX(:)), 100*median(asymY(:)), 100*min(median(asymX, 2)), 100*max(median(asymX, 2)), ...
        100*min(median(asymY, 2)), 100*max(median(asymY, 2)));

    str_title = sprintf('n=%d, nIter=%d B%d Additive noise (%s) vs. ORI gain (%s)', nSubj, nIter, iModelB_noise, nameAsym, nameAsym);
    %----------------------------%
    fxn_drawCorrAsym(asymX'*100, asymY'*100, colors_comb(iLocPair, :), flag_UseRUseRho_corrAsym, flag_CIrange, ...
        x_ticks, y_ticks, nan, nan, flag_plotIdvdCI, flag_plotUnikSymbol, str_title, S.markers_allSubj, flag_plotPurpose)
    %----------------------------%
    fig = gcf;
    xlabel(sprintf('%s of additive noise (%%)', nameAsym), 'FontSize', sz_label);
    ylabel(sprintf('%s of ORI gain (%%)', nameAsym), 'FontSize', sz_label);

    title(gca, '');
    adjustLabels(gca, sz_labelOffset, sz_axOffset);
    saveAndCloseFigure(fig, fullfile(figDir, sprintf('n%d_B%d_L%d%d_corrAsym_Nadd_vs_ORIgain.png', nSubj, iModelB_noise, iLocPair)));
end
fprintf('Figures written to %s\n', figDir);
end

function adjustLabels(ax, sz_labelOffset, sz_axOffset)
% Label spacing as in the Corr / CorrAsym blocks of SX_analysis5_NOM_trialWise.m.
drawnow; ti = ax.TightInset;
ax.XLabel.Units = 'normalized'; ax.YLabel.Units = 'normalized';
ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
newPos = [ti(1) + sz_axOffset, ti(2) + sz_axOffset, 1 - ti(1) - ti(3) - 2*sz_axOffset, 1 - ti(2) - ti(4) - 2*sz_axOffset];
if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55, ax.Position = newPos; end
end

function saveAndCloseFigure(figHandle, outName)
% Copy of the local function in Codes/SX_analysis5_NOM_trialWise.m.
if ~isgraphics(figHandle, 'figure'), return, end
drawnow;
set(figHandle, 'PaperPositionMode', 'auto');
axList = findall(figHandle, 'Type', 'axes');
if numel(axList) == 1
    ax = axList(1); oldUnits = ax.Units; ax.Units = 'normalized';
    drawnow; ti = ax.TightInset;
    left = max(0.20, ti(1) + 0.05); bottom = max(0.18, ti(2) + 0.05);
    right = max(0.04, ti(3) + 0.02); top = max(0.04, ti(4) + 0.02);
    w = 1 - left - right; h = 1 - bottom - top;
    if isfinite(w) && isfinite(h) && w > 0.40 && h > 0.40
        ax.Position = [left, bottom, w, h];
    else
        ax.Position = [0.18, 0.16, 0.74, 0.74];
    end
    ax.Units = oldUnits;
end
fxn_placeStatsText(figHandle);   % re-place fxn_drawCorrAsym's stats box for the final layout
try
    exportgraphics(figHandle, outName, 'Resolution', 300);
catch
    saveas(figHandle, outName);
end
close(figHandle);
end
