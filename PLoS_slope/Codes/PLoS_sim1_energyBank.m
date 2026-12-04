function PLoS_sim1_energyBank()
%PLoS_sim1_energyBank  Generate stimuli at many Gabor contrasts and compute
% their ORI x SF channel energies with the SAME filter bank, stimulus
% construction and energy definition used in the experiment / NOM pipeline.
%
% Stimuli follow fxn_exp/exp_drawStim.m:
%   patch = limit0to1(0.5 + gabor*ratio_gaborInTgt + noise).*mask + 0.5*(1-mask)
% with random Gabor phase per trial (stim.phase is not set in the experiment).
% Energy follows SX_sim04_computeEnergy.m (masked, unit-norm quadrature
% filters; energy = sqrt(sin^2 + cos^2) after subtracting the background).
%
% Common random numbers: the same noise field and phase are used at every
% contrast level, so differences between levels reflect contrast only.
%
% Output: Outputs/PLoS_energyBank.mat

cfg = PLoS_settings();
if ~exist(cfg.outDir, 'dir'), mkdir(cfg.outDir); end
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.codeDir, 'fxn'));

% Load global settings (stim, noise, filters) exactly as the pipeline does
oldDir = pwd; cd(cfg.codesDir);
SX_RC1_setting; %#ok<*NODEF>
cd(oldDir);
stim = rmfield(stim, 'phase'); % random phase per trial, as in the experiment

[filter_sin, filter_cos] = SX_sim02_setFilters(stim, noise.filtersSF_all, filtersOri_all, fxn_getSigma_SPdomain, 0);
[Fs, Fc] = plos_filterMatrices(filter_sin, filter_cos, stim.mask);
nChan = size(Fs, 1);

% Sanity check: vectorized energy == SX_RC4_Energy_parfor
rng(1);
testPatches = cell(1, 3);
for k = 1:3
    nz = exp_CreateFilteredNoise(noise);
    g = exp_CreateGabor(setfield(stim, 'phase', 2*pi*rand), 0.4, 0); %#ok<SFLD>
    testPatches{k} = limit0to1(noise.ratio_base + g*noise.ratio_gaborInTgt + nz).*stim.mask + noise.ratio_base*(1-stim.mask);
end
e_ref = SX_RC4_Energy_parfor(stim.mask, testPatches, filter_sin, filter_cos);
e_vec = plos_energy(testPatches, Fs, Fc, nORI, nSF);
relErr = max(abs(e_ref(:) - e_vec(:))) / max(abs(e_ref(:)));
fprintf('Vectorized energy vs SX_RC4_Energy_parfor: max rel. error = %.2e\n', relErr);
assert(relErr < 1e-8, 'Vectorized energy does not match the pipeline energy.');

% Generate the bank
rng(cfg.seed);
nT = cfg.nTrials;
cst = cfg.cstGrid;
nC = numel(cst);
E_abs      = zeros(nT, nChan, 'single');        % signal absent, with noise
E_prs      = zeros(nC, nT, nChan, 'single');    % signal present, with noise
E_prs_clean = zeros(nC, nT, nChan, 'single');   % signal present, NO external noise
fracClip   = zeros(nC, nT);                     % fraction of in-aperture pixels clipped
inAper = stim.mask(:) > 0;

phase_allT = 2*pi*rand(nT, 1);
fprintf('%s: generating %d trials x %d contrasts ...\n', datetime('now'), nT, nC);
nPix = numel(stim.mask);
for t = 1:nT
    nz = exp_CreateFilteredNoise(noise);
    stim_t = stim; stim_t.phase = phase_allT(t);

    % Column 1 = absent; 2..nC+1 = present with noise; nC+2..2nC+1 = present, no noise
    Pmat = zeros(nPix, 2*nC + 1);
    P_abs = limit0to1(noise.ratio_base + nz).*stim.mask + noise.ratio_base*(1-stim.mask);
    Pmat(:, 1) = P_abs(:) - P_abs(1,1);
    for iC = 1:nC
        g = exp_CreateGabor(stim_t, cst(iC), 0);
        raw = noise.ratio_base + g*noise.ratio_gaborInTgt + nz;
        P = limit0to1(raw).*stim.mask + noise.ratio_base*(1-stim.mask);
        Pmat(:, 1+iC) = P(:) - P(1,1);
        fracClip(iC, t) = mean(raw(inAper) < 0 | raw(inAper) > 1);

        Pc = limit0to1(noise.ratio_base + g*noise.ratio_gaborInTgt).*stim.mask + noise.ratio_base*(1-stim.mask);
        Pmat(:, 1+nC+iC) = Pc(:) - Pc(1,1);
    end
    Emat = sqrt((Fs*Pmat).^2 + (Fc*Pmat).^2)'; % (2nC+1) x nChan, same as plos_energyFlat
    E_abs(t, :) = Emat(1, :);
    E_prs(:, t, :) = reshape(Emat(2:nC+1, :), nC, 1, nChan);
    E_prs_clean(:, t, :) = reshape(Emat(nC+2:end, :), nC, 1, nChan);
    if mod(t, 250) == 0, fprintf('  %s: %d/%d\n', datetime('now'), t, nT); end
end
E_abs_clean = zeros(1, nChan, 'single'); % blank field -> zero energy

fracClip_mean = mean(fracClip, 2);
fprintf('Mean fraction of clipped pixels per contrast:\n'); disp([cst(:), fracClip_mean]);

save(fullfile(cfg.outDir, 'PLoS_energyBank.mat'), 'E_abs', 'E_prs', 'E_prs_clean', 'E_abs_clean', ...
    'cst', 'fracClip_mean', 'phase_allT', 'nORI', 'nSF', 'cfg', '-v7.3');
fprintf('%s: energy bank saved.\n', datetime('now'));
end
