%% PLoS_crit2_replot
% Redraws the Analysis 2 figures (one per criterion source) from saved
% results. The asymmetry rows use the saved statistics; the top row is
% redrawn by fxn_drawCorr, which recomputes its statistics. fxn_drawCorr runs
% its permutations in a parfor, so its p can differ from the CSV in the third
% decimal; run PLoS_crit2_corrAsym instead when the figures must match the
% CSV exactly.
cfg = PLoS_crit_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.critDir, 'fxn'));
set(0, 'DefaultFigureVisible', cfg.figVisible);
load(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'R2', 'measY');
for iSrc = 1:numel(cfg.critSources)
    src = cfg.critSources(iSrc);
    k = find(strcmp({R2.key}, src.key));
    Lc = crit_loadLocValues(cfg, src.key);
    fileFig = fullfile(cfg.figDir, src.fig);
    if ~exist(fileparts(fileFig), 'dir'), mkdir(fileparts(fileFig)); end
    crit_plotCorrAsym(cfg, R2(k).res, R2(k).A, measY, fileFig, R2(k).xv, Lc);
    fprintf('Figure saved to %s\n', fileFig);
end
