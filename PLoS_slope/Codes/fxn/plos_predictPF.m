function out = plos_predictPF(DVabs, DVprs, Nmul, Nadd, Nshared, crit, pairIdx)
%plos_predictPF  Expected yes/no and 2AFC performance of the NOM observer.
%
% Internal noise model identical to fxn_predMetrics_v3.m (single pass):
%   sigma = sqrt(Nshared^2 + Nadd^2 + (Nmul*DV)^2)
%   pYES  = 1 - normcdf(crit, DV, sigma)
% External-noise variability is sampled (the trials); internal noise is
% integrated analytically, so the outputs are expected proportions.
%
% 2AFC (2IFC) observer: picks the interval with the larger noisy DV, i.e.
%   P(correct | s, n) = normcdf((DVs - DVn) / sqrt(sigma_s^2 + sigma_n^2)),
% averaged over random signal/noise pairings (pairIdx, nT x K).
%
% Inputs
%   DVabs  : nT x 1 normalized DVs, signal absent
%   DVprs  : nC x nT normalized DVs, signal present at each contrast
% Outputs (struct)
%   pHit (nC x 1), pFA (scalar), dprime (nC x 1), pC2AFC (nC x 1)

DVabs = DVabs(:);
varConst = Nshared^2 + Nadd^2;
sig_n = max(sqrt(varConst + (Nmul*DVabs).^2), 1e-6);
pFA = mean(1 - normcdf(crit, DVabs, sig_n));

nC = size(DVprs, 1);
pHit = nan(nC, 1);
pC2AFC = nan(nC, 1);
sn_pair = sig_n(pairIdx);       % nT x K
dvn_pair = DVabs(pairIdx);      % nT x K
for iC = 1:nC
    dvs = DVprs(iC, :)';
    sig_s = max(sqrt(varConst + (Nmul*dvs).^2), 1e-6);
    pHit(iC) = mean(1 - normcdf(crit, dvs, sig_s));
    pC2AFC(iC) = mean(normcdf((dvs - dvn_pair) ./ sqrt(sig_s.^2 + sn_pair.^2)), 'all');
end

clip = @(p) min(max(p, 1e-4), 1 - 1e-4);
out.pHit = pHit;
out.pFA = pFA;
out.dprime = norminv(clip(pHit)) - norminv(clip(pFA));
out.pC2AFC = pC2AFC;
end
