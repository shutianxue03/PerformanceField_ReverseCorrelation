function cfg = PLoS_settings()
%PLoS_settings  Settings for the PLoS reviewer simulation (variable Gabor contrast).
%
% Reviewer request: simulate an experiment with variable Gabor contrast,
% using each observer's estimated template and internal-noise parameters,
% and test whether the model predicts psychometric slopes as steep as those
% reported in the literature (e.g., Baker & Meese, 2012).
%
% All scripts in PLoS_slope/ call this function so the settings live
% in one place.

%% Paths
cfg.codeDir  = fileparts(mfilename('fullpath'));          % .../PF_RC/PLoS_slope/Codes (these scripts + fxn/)
cfg.simDir   = fileparts(cfg.codeDir);                    % .../PF_RC/PLoS_slope
cfg.projRoot = fileparts(cfg.simDir);                     % .../PF_RC
cfg.codesDir = fullfile(cfg.projRoot, 'Codes');
cfg.outDir   = fullfile(cfg.simDir, 'Outputs');
cfg.figDir   = fullfile(cfg.simDir, 'Figures');
cfg.dataOOD  = fullfile(cfg.projRoot, 'Data_Human', 'Data_OOD_1919');
cfg.dataNOM  = fullfile(cfg.projRoot, 'Data_Human', 'Data_NOM_Trialwise_1919');

%% Observers / conditions (must match SX_analysis5_NOM_trialWise.m, iRun = 4)
cfg.subjList = {'YK', 'SP', 'SX', 'LS', 'RE', 'MD', 'HL', 'FH', 'HA', 'DT', 'DU', 'SR'};
cfg.nblocks  = [200, 240, 210, 240, 220, 220, 220, 205, 210, 205, 205, 195];
cfg.locs     = 1:5;           % single locations
cfg.nIter    = 200;           % iterations per job in the saved NOM outputs
cfg.jobs     = 1:5;           % 5 jobs x 200 = 1000 resampling iterations
cfg.iModelA  = 1;             % RC-derived template
cfg.iModelB  = 1;             % full model: [Nmul, Nadd, Nshared, criterion]
cfg.nIterUse = 100;           % resampling iterations used per observer x location (random subset of 1000)

%% Contrast grid (same units as dataMatrix column 11; on-screen amplitude = 0.5 x this)
cfg.cstGrid  = logspace(log10(0.05), log10(1.0), 20);
cfg.nTrials  = 2000;          % noise samples per contrast level (shared across levels)
cfg.seed     = 20261203;
cfg.nPairings2AFC = 10;       % random signal/noise pairings per signal trial for 2AFC pC

%% Psychometric-function fitting
% Primary: p(yes) vs contrast (the yes/no task the observers did). The
% Weibull's lower asymptote (guess rate) is fixed, per observer x location x
% iteration x model variant, at that variant's predicted false-alarm rate
% p(yes | signal absent), which is set by the fitted criterion.
% Secondary: 2AFC-equivalent pC vs contrast (guess = 0.5), kept because the
% literature slopes (Baker & Meese, 2012) are 2AFC/2IFC slopes.
cfg.PF_guess2AFC = 0.5;
cfg.PF_lapse = 0;             % expected (noise-free) proportions -> no lapse needed
cfg.dprimeRange_powerLaw = [0.2, 3];  % d' range used to estimate the transducer exponent

%% Simulated model variants: full factorial of three factors (2 x 8 x 2 = 32)
%  1) internal noise: the manuscript's noise models B1-B8, each with its OWN
%     fitted parameters (Outputs of OOD_NOM_Trialwise_fitNOM, n200_J*_A1B*.mat).
%     Parameter layout per model (as in Codes/fxn_NOM/fxn_predMetrics_v3.m):
%       B1 [Nmul Nadd Nshared crit]   B2 [Nadd Nshared crit]   B3 [Nmul Nshared crit]
%       B4 [Nmul Nadd crit]           B5 [Nmul crit]           B6 [Nadd crit]
%       B7 [Nshared crit]             B8 no internal noise (not fitted; B1's
%       criterion is used for the yes/no measures)
%  2) external noise: with (stimuli as in the experiment) / without (blank background)
%  3) template: fitted (template_tmpl, A1) / ideal (Gabor-energy template).
%     No noise model was fitted for the ideal template, so ideal-template
%     cells use the same A1 noise parameters (DVs are normalized the same way).
%  Undefined cells: B8 and B5 without external noise (deterministic response,
%  and d' = 1/Nmul at every contrast, respectively) -> no slope.
cfg.noiseModels = struct( ...
    'name',  {'Full model', 'No Nmul', 'No Nadd', 'No Nshared', 'Nmul only', 'Nadd only', 'Nshared only', 'No internal noise'}, ...
    'iB',    {1, 2, 3, 4, 5, 6, 7, 8}, ...
    'color', {[0 0 0], [0.84 0.37 0.00], [0.00 0.62 0.45], [0.80 0.47 0.74], ...
              [0.90 0.62 0.00], [0.34 0.71 0.91], [0.60 0.40 0.20], [0.13 0.40 0.67]});
tmplNames = {'fitted', 'ideal'}; extNames = {'with ext. noise', 'no ext. noise'}; extTags = {'ext', 'noExt'};
k = 0; cfg.conds = struct('name', {}, 'tag', {}, 'template', {}, 'extNoise', {}, 'iModelB', {}, 'defined', {});
for iT = 1:2
    for iE = 1:2
        for iB = 1:8
            k = k + 1;
            ext = iE == 1;
            cfg.conds(k).name = sprintf('%s | %s template | %s', cfg.noiseModels(iB).name, tmplNames{iT}, extNames{iE});
            cfg.conds(k).tag = sprintf('B%d_%s_%s', iB, tmplNames{iT}, extTags{iE});
            cfg.conds(k).template = tmplNames{iT};
            cfg.conds(k).extNoise = ext;
            cfg.conds(k).iModelB = iB;
            cfg.conds(k).defined = ext || ~ismember(iB, [5 8]);
        end
    end
end
cfg.condIdx = @(iB, tmpl, ext) find([cfg.conds.iModelB] == iB & strcmp({cfg.conds.template}, tmpl) & [cfg.conds.extNoise] == ext);

%% Literature reference values for the Weibull slope (2AFC contrast detection)
% Verified against Baker & Meese (2012, JoV 12(10):20), Experiment 1 and Fig. 3a:
%  - beta without external noise "typical values of around 3-4" (Mayer &
%    Tyler, 1986; Meese et al., 2006); geometric mean over 18 studies 3.03.
%  - with the highest external-noise level: geometric mean 2.02 (18 studies).
%  - Birdsall linearization (linear observer, d' proportional to c): beta ~ 1.3.
cfg.lit(1).label = 'No-noise detection (\beta \approx 3-4)';
cfg.lit(1).range = [3, 4];
cfg.lit(2).label = 'Linear ideal observer (\beta \approx 1.3)';
cfg.lit(2).range = [1.2, 1.4];

% Baker & Meese (2012) Fig. 3a summary points: [beta without noise, beta with noise]
cfg.BM2012.geoMean    = [3.03, 2.02];    % geometric mean across 18 studies
cfg.BM2012.linear     = 1.3;             % orange line in Fig. 3a
% Their own observers: beta at detection threshold "around 3.5" (x values
% approximate); with 2D white noise DHB 1.22, LP 1.82; with 0D noise DHB 1.28, LP 1.47.
cfg.BM2012.obs2D      = [3.5 1.22; 3.5 1.82];
cfg.BM2012.obs0D      = [3.5 1.28; 3.5 1.47];

end
