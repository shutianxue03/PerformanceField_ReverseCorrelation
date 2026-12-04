function PLoS_sim4_BM2012overlay(checkCalib)
%PLoS_sim4_BM2012overlay  Overlay the model's predicted slopes on Baker &
% Meese (2012, JoV 12(10):20) Figure 3a and 3b.
%
% The original panels are shown faded; the No Nmul model (fitted template,
% its own fitted noise parameters) is drawn on top as one dot per location
% (mean +/- 1 SEM across observers), coloured as in the manuscript, in the
% panels' own data coordinates.
%   (a) beta in external noise vs beta without external noise
%   (b) beta in external noise at 2 noise dimensions: our noise is a static
%       2D field (varies in orientation and spatial frequency, not in time)
% The model shown is set by iBshow / tmplShow below.
%
% Slopes plotted here are the Weibull beta of the 2AFC-equivalent pC
% (betaSubjLoc2AFC), NOT the p(yes) beta of the main figure: Baker & Meese's
% slopes come from 2AFC/2IFC experiments, and a yes/no p(yes) slope (whose
% lower asymptote is the false-alarm rate) is not on the same scale.
%
% Source images (git-ignored, for internal use / reviewer response only):
%   Figures/BM2012_Fig3a_crop.png, Figures/BM2012_Fig3b_crop.png
% Made from page 6 of the paper PDF with
%   pdftoppm -f 6 -l 6 -r 600 -png paper.pdf p6
%   magick p6-06.png -crop 2340x1440+180+480  +repage BM2012_Fig3a_crop.png
%   magick p6-06.png -crop 1620x1440+180+1950 +repage BM2012_Fig3b_crop.png
% Pixel calibration below was read from the tick marks of those crops and
% checked against the unity line and the beta = 1.3 line (checkCalib = true
% draws both on top).
%
% Requires Outputs/PLoS_PFsim_summary.mat (written by PLoS_sim3_plotStats).

if nargin < 1, checkCalib = false; end
cfg = PLoS_settings();
S = load(fullfile(cfg.outDir, 'PLoS_PFsim_summary.mat'));
NM = cfg.noiseModels;
iBshow = 2; tmplShow = 'fitted';           % No Nmul, fitted template
% Location colours as in the manuscript (Codes/fxn_analysis_RC_v2/SX_RC1_setting.m, colors_comb).
colLoc = [0 0 0; 0 .75 0; 0 0 1; 0 .35 0; 1 0 0];
namesLoc = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM'}; nL = numel(namesLoc);
bN = squeeze(S.betaSubjLoc2AFC(cfg.condIdx(iBshow, tmplShow, true), :, :));    % observer x location (2AFC beta)
b0 = squeeze(S.betaSubjLoc2AFC(cfg.condIdx(iBshow, tmplShow, false), :, :));
msem = @(v) deal(mean(v, 'omitnan'), std(v, 'omitnan') / sqrt(sum(~isnan(v))));

% Pixel calibration (600-dpi crops): px = p0 + slope * log2(beta)
calA.x = @(b) 582  + 275.7 * log2(b);
calA.y = @(b) 1006 - 276.0 * log2(b);
calB.x = @(d) 540  + 257.3 * d;
calB.y = @(b) 980  - 274.5 * log2(b);

alphaImg = 0.25;
fig = figure('Color', 'w', 'Position', [50 50 2500 1020], 'Visible', 'off');
set(fig, 'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica');
% dot style matches Figures/PLoS_Fig_PFslopes.png: location colours, white edge, error bars in the dot colour
msDot = 24; lwErr = 4;

% ---------- (a) ----------
Ia = readRGB(fullfile(cfg.figDir, 'BM2012_Fig3a_crop.png'));
ax = axes(fig, 'Position', [0.005 0.02 0.585 0.96]); hold(ax, 'on');
image(ax, Ia, 'AlphaData', alphaImg);
axis(ax, 'image', 'off'); set(ax, 'YDir', 'reverse');
for iL = 1:nL
    [my, sy] = msem(bN(:, iL)); [mx, sx] = msem(b0(:, iL));
    plot(ax, calA.x([mx-sx mx+sx]), calA.y(my)*[1 1], '-', 'Color', colLoc(iL, :), 'LineWidth', lwErr);
    plot(ax, calA.x(mx)*[1 1], calA.y([my-sy my+sy]), '-', 'Color', colLoc(iL, :), 'LineWidth', lwErr);
    plot(ax, calA.x(mx), calA.y(my), 'o', 'MarkerSize', msDot, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 2.5);
end
if checkCalib
    plot(ax, calA.x([0.5 11]), calA.y([0.5 11]), 'c--');
    plot(ax, calA.x([0.5 11]), calA.y(1.3)*[1 1], 'c--');
end

% ---------- (b) ----------
Ib = readRGB(fullfile(cfg.figDir, 'BM2012_Fig3b_crop.png'));
ax = axes(fig, 'Position', [0.60 0.02 0.395 0.96]); hold(ax, 'on');
image(ax, Ib, 'AlphaData', alphaImg);
axis(ax, 'image', 'off'); set(ax, 'YDir', 'reverse');
xOff = 2.2 + 0.14 * (0:nL-1);   % just right of the published d = 2 column
for iL = 1:nL
    [my, sy] = msem(bN(:, iL));
    plot(ax, calB.x(xOff(iL))*[1 1], calB.y([my-sy my+sy]), '-', 'Color', colLoc(iL, :), 'LineWidth', lwErr);
    plot(ax, calB.x(xOff(iL)), calB.y(my), 'o', 'MarkerSize', msDot, 'MarkerFaceColor', colLoc(iL, :), ...
        'MarkerEdgeColor', 'w', 'LineWidth', 2.5);
end
if checkCalib
    plot(ax, calB.x([-0.9 3.9]), calB.y(1.3)*[1 1], 'c--');
    plot(ax, calB.x([0 1 2 3]), calB.y([1 1 1 1]), 'c+');
end

% no location key here: the colours are keyed in Figures/PLoS_Fig_PFslopes.png

out = fullfile(cfg.figDir, 'PLoS_Fig_BM2012_Fig3overlay');
if checkCalib, out = [out '_calibCheck']; end
exportgraphics(fig, [out '.png'], 'Resolution', 200);
close(fig);
fprintf('Wrote %s.png\n', out);
end

function I = readRGB(f)
% PNG crops may be indexed (palette) images; return truecolor uint8.
[I, map] = imread(f);
if ~isempty(map), I = im2uint8(ind2rgb(I, map)); end
end
