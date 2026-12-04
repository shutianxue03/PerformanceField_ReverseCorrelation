function PLoS_sim2_predictPF(subjIdx)
%PLoS_sim2_predictPF  Predict psychometric functions for each observer x
% location from the fitted NOM (template + internal noise + criterion),
% and run validation checks against the observer's real data.
%
% For each observer x location x resampling iteration (cfg.nIterUse drawn
% from the 1000 saved iterations), and for each model variant in cfg.conds
% (noise model B1-B8 with its own fitted parameters x external noise x template):
%   DV = template(:)' * energy / DV_scaleFactor        (as in compDV_A12)
%   -> expected p(yes)(c) = pHit(c), pFA, d'(c), 2AFC pC(c)   (plos_predictPF)
%   -> Weibull fit to p(yes)(c), guess fixed at pFA: alphaYN, betaYN  (primary)
%   -> Weibull fit to 2AFC pC(c), guess = 0.5: alpha2AFC, beta2AFC  (for the
%      comparison with the 2AFC literature, PLoS_sim4_BM2012overlay)
%   -> transducer exponent k from log d' vs log c
%
% Validation (per observer x location):
%   V1: simulated vs real mean channel energy, signal absent and present
%   V2: std of reconstructed real DVs vs saved DV_scaleFactor
%   V3: predicted d' at the observer's contrast vs observed d'
%
% Usage: PLoS_sim2_predictPF            % all observers
%        PLoS_sim2_predictPF(3)         % observer #3 only (for batch runs)
% Output: Outputs/PLoS_PFsim_<subj>.mat (one per observer)

cfg = PLoS_settings();
addpath(genpath(cfg.codesDir));
addpath(fullfile(cfg.codeDir, 'fxn'));
if nargin < 1 || isempty(subjIdx), subjIdx = 1:numel(cfg.subjList); end

B = load(fullfile(cfg.outDir, 'PLoS_energyBank.mat'), 'E_abs', 'E_prs', 'E_prs_clean', 'cst', 'fracClip_mean');
cst = B.cst(:)'; nC = numel(cst);
[~, nT, nChan] = size(B.E_prs);
Eabs   = double(B.E_abs);                                % nT x nChan
Eprs   = double(reshape(B.E_prs, nC*nT, nChan));         % (nC*nT) x nChan
EprsCl = double(reshape(B.E_prs_clean, nC*nT, nChan));

% Fixed random pairings for 2AFC (common across observers / conditions)
rs = RandStream('Threefry', 'Seed', cfg.seed + 1);
pairIdx = randi(rs, nT, nT, cfg.nPairings2AFC);

nCond = numel(cfg.conds);
nL = numel(cfg.locs);
nIt = cfg.nIterUse;
nIterTot = cfg.nIter * numel(cfg.jobs);

for iS = subjIdx
    subj = cfg.subjList{iS};
    fprintf('\n%s: === %s ===\n', datetime('now'), subj);

    % Real data (for validation)
    fOOD = fullfile(cfg.dataOOD, sprintf('%s%d', subj, cfg.nblocks(iS)));
    D = load(fullfile(fOOD, sprintf('%s_behavMeas.mat', subj)), 'dataMatrix'); D = D.dataMatrix;
    R = load(fullfile(fOOD, sprintf('%s_energy_T_19_19.mat', subj)), 'e3D_target_allT');
    Ereal = reshape(R.e3D_target_allT, size(R.e3D_target_allT, 1), []); clear R

    res = struct();
    res.subj = subj; res.cst = cst; res.conds = cfg.conds; res.locs = cfg.locs;
    res.alphaYN   = nan(nCond, nL, nIt);   % Weibull on p(yes), guess = pFA
    res.betaYN    = nan(nCond, nL, nIt);
    res.fitOKYN   = false(nCond, nL, nIt);
    res.alpha2AFC = nan(nCond, nL, nIt);   % Weibull on 2AFC pC, guess = 0.5
    res.beta2AFC  = nan(nCond, nL, nIt);
    res.fitOK2AFC = false(nCond, nL, nIt);
    res.kPow   = nan(nCond, nL, nIt);
    res.pYes   = nan(nCond, nL, nIt, nC);  % p(yes | signal present at contrast c) = pHit(c)
    res.pC2AFC = nan(nCond, nL, nIt, nC);
    res.dprime = nan(nCond, nL, nIt, nC);
    res.pFA    = nan(nCond, nL, nIt);
    res.params = cell(1, 7);   % per noise model B1-B7: nL x nIt x nParams
    res.cstSubj = nan(1, nL);
    res.dprimeObs = nan(nL, nIt);
    res.dprimePredAtCst = nan(nL, nIt);
    res.val.corrEabs = nan(1, nL);  res.val.ratioEabs = nan(1, nL);
    res.val.corrEprs = nan(1, nL);  res.val.ratioEprs = nan(1, nL);
    res.val.scaleRatio = nan(nL, nIt);
    res.val.meanE = cell(1, nL);

    for iL = 1:nL
        L = cfg.locs(iL);
        fNOM = fullfile(cfg.dataNOM, subj, sprintf('L%d', L));

        % --- Gather the 1000 iterations across jobs
        tmpl = nan(nIterTot, nChan); scl = nan(nIterTot, 1);
        prm = cell(1, 7); dObs = nan(nIterTot, 1);
        tmplIdeal = [];
        for j = cfg.jobs
            idx = (j-1)*cfg.nIter + (1:cfg.nIter);
            A = load(fullfile(fNOM, sprintf('n%d_J%d_A%d_compDV.mat', cfg.nIter, j, cfg.iModelA)), ...
                'template_tmpl_allIter', 'data_train_allIter', 'data_metrics_allIter', 'template_ideal');
            for iB = 1:7   % each noise model's own fit
                P = load(fullfile(fNOM, sprintf('n%d_J%d_A%dB%d.mat', cfg.nIter, j, cfg.iModelA, iB)), 'params_est_allIter');
                if j == cfg.jobs(1), prm{iB} = nan(nIterTot, size(P.params_est_allIter, 2)); end
                prm{iB}(idx, :) = P.params_est_allIter;
            end
            tmpl(idx, :) = reshape(A.template_tmpl_allIter, cfg.nIter, []);
            scl(idx) = cellfun(@(d) d.DV_scaleFactor, A.data_train_allIter);
            dObs(idx) = A.data_metrics_allIter(:, 1, 1); % full dataset, d'
            if isempty(tmplIdeal), tmplIdeal = A.template_ideal(:); end
        end
        rsIt = RandStream('Threefry', 'Seed', cfg.seed + 100*iS + L);
        itUse = sort(randperm(rsIt, nIterTot, nIt));

        % --- Observer's contrast and real trials at this location
        inL = D(:, 5) == L;
        isPRS = D(:, 6) == 1;
        cSubj = mean(D(inL & isPRS, 11));
        res.cstSubj(iL) = cSubj;

        % V1: energy validation
        mAbsReal = mean(Ereal(inL & ~isPRS, :), 1);
        mPrsReal = mean(Ereal(inL & isPRS, :), 1);
        mAbsSim = mean(Eabs, 1);
        mPrsGrid = squeeze(mean(B.E_prs, 2));                      % nC x nChan
        mPrsSim = interp1(log(cst), double(mPrsGrid), log(cSubj));  % 1 x nChan
        res.val.corrEabs(iL)  = corr(mAbsReal(:), mAbsSim(:));
        res.val.ratioEabs(iL) = mean(mAbsSim) / mean(mAbsReal);
        res.val.corrEprs(iL)  = corr(mPrsReal(:) - mAbsReal(:), mPrsSim(:) - mAbsSim(:));
        res.val.ratioEprs(iL) = mean(mPrsSim - mAbsSim) / mean(mPrsReal - mAbsReal);
        res.val.meanE{iL} = [mAbsReal; mAbsSim; mPrsReal; mPrsSim];

        % Ideal-template scale: SD of real DVs at this location (as compDV does)
        sclIdeal = std(Ereal(inL, :) * tmplIdeal);
        ErealL = Ereal(inL, :);

        % --- Loop over iterations
        A_ = nan(nCond, nIt); B_ = A_; K_ = A_; F_ = A_; OK_ = false(nCond, nIt);
        A2_ = A_; B2_ = A_; OK2_ = OK_;
        PC_ = nan(nCond, nIt, nC); DP_ = PC_; PY_ = PC_;
        dPredAt = nan(1, nIt); sRatio = nan(1, nIt);
        prmUse = cellfun(@(x) x(itUse, :), prm, 'UniformOutput', false);
        tmplUse = tmpl(itUse, :); sclUse = scl(itUse);
        conds = cfg.conds;
        parfor ii = 1:nIt
            w = tmplUse(ii, :)';
            sRatio(ii) = std(ErealL * w) / sclUse(ii); % V2
            for iCnd = 1:nCond
                cd_ = conds(iCnd);
                if ~cd_.defined, continue; end   % no slope exists (see PLoS_settings)
                if strcmp(cd_.template, 'ideal'), ww = tmplIdeal; s = sclIdeal;
                else, ww = w; s = sclUse(ii); end
                if cd_.extNoise
                    dvA = Eabs * ww / s;
                    dvP = reshape(Eprs * ww / s, nC, nT);
                else
                    dvA = zeros(nT, 1);
                    dvP = reshape(EprsCl * ww / s, nC, nT);
                end
                iB = cd_.iModelB;
                critB1 = prmUse{1}(ii, 4);
                if iB <= 7, pB = prmUse{iB}(ii, :); else, pB = []; end
                [Nmul, Nadd, Nshared, crit] = plos_noiseParams(iB, pB, critB1);
                o = plos_predictPF(dvA, dvP, Nmul, Nadd, Nshared, crit, pairIdx);
                [a, b, ok] = plos_fitWeibull(cst, o.pHit, nT, o.pFA, cfg.PF_lapse);            % p(yes)
                [a2, b2, ok2] = plos_fitWeibull(cst, o.pC2AFC, nT, cfg.PF_guess2AFC, cfg.PF_lapse); % 2AFC
                sel = o.dprime > cfg.dprimeRange_powerLaw(1) & o.dprime < cfg.dprimeRange_powerLaw(2);
                k = nan;
                if nnz(sel) >= 3
                    pp = polyfit(log(cst(sel)'), log(o.dprime(sel)), 1); k = pp(1);
                end
                A_(iCnd, ii) = a; B_(iCnd, ii) = b; K_(iCnd, ii) = k; OK_(iCnd, ii) = ok;
                A2_(iCnd, ii) = a2; B2_(iCnd, ii) = b2; OK2_(iCnd, ii) = ok2;
                F_(iCnd, ii) = o.pFA;
                PY_(iCnd, ii, :) = o.pHit; PC_(iCnd, ii, :) = o.pC2AFC; DP_(iCnd, ii, :) = o.dprime;
                if iCnd == 1 % V3: full model, d' at the observer's own contrast
                    dPredAt(ii) = interp1(log(cst), o.dprime, log(cSubj));
                end
            end
        end
        res.alphaYN(:, iL, :) = A_; res.betaYN(:, iL, :) = B_; res.fitOKYN(:, iL, :) = OK_;
        res.alpha2AFC(:, iL, :) = A2_; res.beta2AFC(:, iL, :) = B2_; res.fitOK2AFC(:, iL, :) = OK2_;
        res.kPow(:, iL, :) = K_; res.pFA(:, iL, :) = F_;
        res.pYes(:, iL, :, :) = PY_; res.pC2AFC(:, iL, :, :) = PC_; res.dprime(:, iL, :, :) = DP_;
        for iB = 1:7, res.params{iB}(iL, :, :) = prmUse{iB}; end
        res.dprimeObs(iL, :) = dObs(itUse);
        res.dprimePredAtCst(iL, :) = dPredAt;
        res.val.scaleRatio(iL, :) = sRatio;

        iNoNmul = cfg.condIdx(2, 'fitted', true);
        fprintf('  L%d: c=%.3f | No Nmul: pFA=%.3f beta p(yes)=%.2f beta 2AFC=%.2f | d''pred=%.2f vs obs=%.2f | E-corr abs=%.3f prs=%.3f | scale ratio=%.2f\n', ...
            L, cSubj, median(F_(iNoNmul, :)), median(B_(iNoNmul, :)), median(B2_(iNoNmul, :)), median(dPredAt), median(dObs(itUse)), ...
            res.val.corrEabs(iL), res.val.corrEprs(iL), median(sRatio));
    end
    res.fracClip = B.fracClip_mean;
    save(fullfile(cfg.outDir, sprintf('PLoS_PFsim_%s.mat', subj)), 'res');
end
fprintf('\n%s: done.\n', datetime('now'));
end
