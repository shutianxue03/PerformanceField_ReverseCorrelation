%% PLoS_crit_runAll
% Run the whole criterion check (reviewer response, PLOS Comput Biol).
% Run from any folder:  run('/path/to/PF_RC/PLoS_criterion/PLoS_crit_runAll.m')
%
% Reads (never modifies):
%   Outputs/NOM_Trialwise_n12/n12_n1000.mat  (compiled by SX_analysis5_NOM_trialWise, iRun = 4)
% Writes: PLoS_criterion/Outputs/*, PLoS_criterion/Figures/*.png

clear; close all;
thisDir = fileparts(mfilename('fullpath'));
cd(thisDir);
cfg = PLoS_crit_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
if ~exist(cfg.figDir, 'dir'), mkdir(cfg.figDir); end

diary(fullfile(cfg.outDir, 'PLoS_crit_log.txt'));
fprintf('\n===== PLoS criterion check: %s =====\n', string(datetime('now')));

run(fullfile(thisDir, 'PLoS_crit0_checkHelper.m'));   % helper == fxn_drawCorrAsym
run(fullfile(thisDir, 'PLoS_crit2_corrAsym.m'));      % analysis 2 + figures (c_SDT, c_NOM)
run(fullfile(thisDir, 'PLoS_crit3_partialCorr.m'));   % analysis 3
run(fullfile(thisDir, 'PLoS_crit_writeSummary.m'));   % one CSV

fprintf('===== Done: %s =====\n', string(datetime('now')));
diary off;
