function PLoS_HVAxVMA_corr()
%PLoS_HVAxVMA_corr  Across observers, is an observer's HVA correlated with
% their VMA? One figure per measure:
%   ORI gain        margParams_ORI_allCond(..., 1)  family 10 {gain, kappa, baseline}: gain
%   ORI bandwidth   margTunC_ORI_allCond(..., 2)    family 10 tuning characteristic: width (deg)
%   SF gain         margParams_SF_allCond(..., 2)   family 2 {peak SF, gain, tuning, baseline}: gain
%   SF bandwidth    margTunC_SF_allCond(..., 3)     family 2 tuning characteristic: width (octaves)
%   Additive noise  params_allCond(1, 2, ..., 1)    noise model B2 ('No Nmul'), parameter 1
%   Shared noise    params_allCond(1, 2, ..., 2)    noise model B2, parameter 2
% Tuning measures: RC-derived template (A1), template set (dataset 1); they do
% not depend on the noise model B (B1 used).
%
% HVA = (HM - VM) / (HM + VM)      locations 6 vs 7
% VMA = (LVM - UVM) / (LVM + UVM)  locations 5 vs 3
% computed per observer x resampling iteration, plotted in %.
%
% Drawn with Codes/XueLandyCarrasco/fxn_drawCorrAsym.m (as the CorrAsym
% figures of SX_analysis5_NOM_trialWise.m): one point per observer (median
% over 1000 iterations, 68% CI bars), Spearman's rho on the medians with a
% permutation p (two-tailed, 95% CI; no directional hypothesis) and a
% bootstrap CI over observers. Title removed and axis labels at 0.8x size,
% as in PLoS_ORIxIN.
%
% Input : Outputs/NOM_Trialwise_n12/n12_n1000.mat
% Output: PLoS_HVAxVMA/Figures/n12_corr_HVA_vs_VMA_<measure>.png
%         PLoS_HVAxVMA/Outputs/PLoS_HVAxVMA_stats.csv

codeDir  = fileparts(mfilename('fullpath'));
outRoot  = fileparts(codeDir);
projRoot = fileparts(outRoot);
codesDir = fullfile(projRoot, 'Codes');
figDir = fullfile(outRoot, 'Figures'); outDir = fullfile(outRoot, 'Outputs');
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(genpath(codesDir));
set(0, 'DefaultFigureVisible', 'off');
oldDir = pwd; cd(codesDir); SX_RC1_setting; cd(oldDir);   % colors_comb

S = load(fullfile(projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat'), ...
    'params_allCond', 'margParams_ORI_allCond', 'margParams_SF_allCond', ...
    'margTunC_ORI_allCond', 'margTunC_SF_allCond', 'markers_allSubj');
nSubj = numel(S.markers_allSubj);
iA = 1; iBtun = 1; iBnoise = 2; iDS = 1;
locHVA = [6 7]; locVMA = [5 3];

M = struct('tag', {}, 'label', {}, 'get', {});
M(end+1) = struct('tag', 'ORIgain',      'label', 'ORI gain',      'get', @(L) squeeze(S.margParams_ORI_allCond(iA, iBtun, L, :, :, iDS, 1)));
M(end+1) = struct('tag', 'ORIbandwidth', 'label', 'ORI bandwidth', 'get', @(L) squeeze(S.margTunC_ORI_allCond(iA, iBtun, L, :, :, iDS, 2)));
M(end+1) = struct('tag', 'SFgain',       'label', 'SF gain',       'get', @(L) squeeze(S.margParams_SF_allCond(iA, iBtun, L, :, :, iDS, 2)));
M(end+1) = struct('tag', 'SFbandwidth',  'label', 'SF bandwidth',  'get', @(L) squeeze(S.margTunC_SF_allCond(iA, iBtun, L, :, :, iDS, 3)));
M(end+1) = struct('tag', 'Nadd',         'label', 'additive noise', 'get', @(L) squeeze(S.params_allCond(iA, iBnoise, L, :, :, 1)));
M(end+1) = struct('tag', 'Nshared',      'label', 'shared noise',  'get', @(L) squeeze(S.params_allCond(iA, iBnoise, L, :, :, 2)));

asym = @(v) squeeze((v(1, :, :) - v(2, :, :)) ./ (v(1, :, :) + v(2, :, :)));   % 2 x nSubj x nIter -> nSubj x nIter
sz_label = 0.8 * 55; sz_labelOffset = 0.01; sz_axOffset = 0.05;
T = table();
for k = 1:numel(M)
    hva = asym(M(k).get(locHVA)); vma = asym(M(k).get(locVMA));   % nSubj x nIter
    nIter = size(hva, 2);
    assert(all(isfinite(hva(:))) && all(isfinite(vma(:))), '%s: non-finite asymmetry values', M(k).tag);
    x = 100*median(hva, 2); y = 100*median(vma, 2);
    % stats on the medians (as fxn_drawCorrAsym): Spearman rho, permutation p (two-tailed, same seed)
    rho = corr(x, y, 'Type', 'Spearman'); r = corr(x, y, 'Type', 'Pearson');
    rng(1, 'twister'); nPerm = 1e4; rhoP = nan(nPerm, 1);
    for iP = 1:nPerm, rhoP(iP) = corr(x, y(randperm(nSubj)), 'Type', 'Spearman'); end
    pPerm = mean(abs(rhoP) >= abs(rho));
    T = [T; table(string(M(k).tag), median(x), median(y), rho, pPerm, r, ...
        'VariableNames', {'measure', 'HVA_median_pct', 'VMA_median_pct', 'spearman_rho', 'p_perm_2tailed', 'pearson_r'})]; %#ok<AGROW>
    fprintf('%-13s HVA med %6.1f%%  VMA med %6.1f%%  rho = %+.2f (perm p = %.3f), r = %+.2f\n', M(k).tag, median(x), median(y), rho, pPerm, r);

    % common symmetric range for x and y, from a set of round limits (tick step = lim/2)
    limSet = [10 20 30 40 50 60 80 100 120 150 200];
    lim = limSet(find(limSet >= 1.08*max(abs([x; y])), 1));
    ticks = linspace(-lim, lim, 5);
    %----------------------------%
    fxn_drawCorrAsym(100*hva', 100*vma', colors_comb([6 5], :), 'useRho', 0, ticks, ticks, nan, nan, ...
        1, 0, '', S.markers_allSubj, 'paper')
    %----------------------------%
    fig = gcf; ax = gca;
    title(ax, '');
    xlabel(ax, sprintf('HVA of %s (%%)', M(k).label), 'FontSize', sz_label);
    ylabel(ax, sprintf('VMA of %s (%%)', M(k).label), 'FontSize', sz_label);
    drawnow; ti = ax.TightInset;
    ax.XLabel.Units = 'normalized'; ax.YLabel.Units = 'normalized';
    ax.XLabel.Position(2) = ax.XLabel.Position(2) - sz_labelOffset;
    ax.YLabel.Position(1) = ax.YLabel.Position(1) - sz_labelOffset;
    newPos = [ti(1) + sz_axOffset, ti(2) + sz_axOffset, 1 - ti(1) - ti(3) - 2*sz_axOffset, 1 - ti(2) - ti(4) - 2*sz_axOffset];
    if all(isfinite(newPos)) && newPos(3) >= 0.55 && newPos(4) >= 0.55, ax.Position = newPos; end
    saveAndCloseFigure(fig, fullfile(figDir, sprintf('n%d_corr_HVA_vs_VMA_%s.png', nSubj, M(k).tag)));
end
T.n_subj = repmat(nSubj, height(T), 1); T.n_iter = repmat(nIter, height(T), 1);
writetable(T, fullfile(outDir, 'PLoS_HVAxVMA_stats.csv'));
fprintf('Figures written to %s\n', figDir);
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
