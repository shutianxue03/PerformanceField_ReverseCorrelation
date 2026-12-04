function cfg = PLoS_crit_settings()
%PLoS_crit_settings  Settings for the PLoS reviewer check on decision criterion.
%
% Reviewer request: show that location differences in decision criterion
% (c ~ 0 at UVM, ~ -0.15 at HM and LVM) do not confound the template-based
% results. Templates are estimated from signal-absent trials only, so a
% location with fewer "present" responses could yield noisier weights and a
% smaller orientation gain.
%
% Analyses (numbering follows the reviewer-response plan; 4 and 5 not run):
%   1. False-alarm counts per observer x location; HM vs VM, LVM vs UVM.
%   2. Criterion asymmetry (difference) vs CS / gain / additive-noise asymmetry.
%   3. Partial Spearman correlations of the paper's key asymmetry
%      correlations, controlling for criterion asymmetry.
%
% All scripts in PLoS_criterion/ call this function so settings live in one place.

%% Paths
cfg.critDir  = fileparts(mfilename('fullpath'));          % .../PF_RC/PLoS_criterion
cfg.projRoot = fileparts(cfg.critDir);                    % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.critDir, 'Outputs');
cfg.figDir   = fullfile(cfg.critDir, 'Figures');
cfg.fileCompiled = fullfile(cfg.projRoot, 'Outputs', 'NOM_Trialwise_n12', 'n12_n1000.mat');
cfg.fileSummaryCSV = fullfile(cfg.outDir, 'PLoS_crit_summary.csv');

%% Observers (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.nSubj    = numel(cfg.subjList);

%% Locations (namesLocComb in SX_RC1_setting.m)
% 1 Fovea, 2 LHM, 3 UVM, 4 RHM, 5 LVM, 6 HM = mean(2,4), 7 VM = mean(3,5)
cfg.namesLocComb = {'Fovea', 'LHM', 'UVM', 'RHM', 'LVM', 'HM', 'VM', 'Peri.'};
cfg.locPeri  = [2, 4, 3, 5];          % perifoveal single locations (LHM, RHM, UVM, LVM)
cfg.iLoc_HM  = 6;  cfg.iLoc_VM  = 7;
cfg.iLoc_LVM = 5;  cfg.iLoc_UVM = 3;
% Asymmetry definitions: A - B (or (A-B)/(A+B)), same order as iLocGroups_all
cfg.asymNames = {'HVA', 'VMA'};
cfg.asymPairs = {[6, 7], [5, 3]};     % HVA = HM vs VM; VMA = LVM vs UVM

%% Indices into the compiled arrays (see SX_analysis5_NOM_trialWise.m)
cfg.iModelA       = 1;   % RC-derived template
cfg.iModelB_tmpl  = 1;   % template-derived quantities are identical across Model B
cfg.iModelB_noise = 2;   % 'NoMulti' model, the one used for NOM-parameter plots in the paper
cfg.iParam_Nadd   = 1;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}
cfg.iDataset_RC   = 1;   % 1 = template set (iDataset_plotRC)
cfg.iParam_gain   = 1;   % namesParams_all{10} = {'gain','kappa','baseline'} (von Mises, ORI)
cfg.iParam_kappa  = 2;   % ORI selectivity (von Mises kappa)
cfg.iParam_SFgain = 2;   % namesParams_all{2} = {'peak SF','gain','tuning','baseline'} (log parabola, SF)
cfg.iParam_SFwidth = 3;  % SF bandwidth (log-parabola width, log10 units)
cfg.iParam_Nshared = 2;  % Model B2 shared noise

%% Shifted criterion for the (A-B)/(A+B) index (analysis 2, x-axis version 'critShiftIndex')
% c is mostly negative, so (c_A - c_B)/(c_A + c_B) is undefined in sign and
% explodes when c_A + c_B ~ 0. All criteria are shifted by ONE constant k
% (same for every observer, location and asymmetry) so that the lowest
% criterion among HM, VM, LVM, UVM becomes critShiftMin z-units:
%   k = critShiftMin - min(c),   c' = c + k
cfg.critShiftMin = 1;

%% Analysis 2 figure
cfg.analysis2_xKey = 'critShiftIndex';   % x-axis version kept for the asymmetry rows (see crit_xVersions)
cfg.locsCorr = [6, 5, 3];                % top-row location-level correlations: HM, LVM, UVM (paper's L653)
% Criterion sources: c_SDT (behavioural SDT criterion, criterion_allSubj, one value per observer)
% and c_NOM (Model B2 'CriterionNOM', parameter 3, one value per resampling iteration).
% One figure per source; fig is relative to cfg.figDir.
cfg.critSources = struct( ...
    'key',   {'SDT', 'NOM'}, ...
    'tex',   {'c_{SDT}', 'c_{NOM}'}, ...
    'units', {'z units', 'a.u.'}, ...
    'fig',   {'PLoS_crit2_corr+corrAsym_cSDT.png', 'PLoS_crit2_corr+corrAsym_cNOM.png'});
cfg.iParam_cNOM = 3;   % namesModelBparams{2} = {'Additive noise','Shared noise','CriterionNOM'}


%% Statistics (same values as fxn_drawBars / fxn_drawCorrAsym)
cfg.nPerm    = 1e4;
cfg.nBoot    = 1e4;
cfg.seedPerm = 1;
cfg.seedBoot = 2;
cfg.CI95     = 0.95;
cfg.CI90     = 0.90;   % one-tailed tests

%% Plotting
cfg.colors_comb = [0,0,0; 0,.75,0; 0,0,1; 0,.35,0; 1,0,0; 0,.5,0; .5,0,1; .5,.5,.5];
cfg.figVisible  = 'off';
end
