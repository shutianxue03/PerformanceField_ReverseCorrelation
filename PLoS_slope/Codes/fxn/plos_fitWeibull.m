function [alpha, beta, ok] = plos_fitWeibull(cst, p, N, guess, lapse)
%plos_fitWeibull  ML fit of a Weibull (Palamedes PAL_Weibull) to expected
% proportions p(c):  P(c) = guess + (1 - guess - lapse) * (1 - exp(-(c/alpha)^beta)).
%   Used for both p(yes) (guess = predicted false-alarm rate) and 2AFC pC
%   (guess = 0.5). p are expected proportions; N is the nominal trial count
%   per level. Only alpha (threshold) and beta (slope) are free; guess and
%   lapse are fixed.
%   ok = false if the threshold is not bracketed by the contrast grid, i.e.
%   p never rises above the midpoint between guess and 1 - lapse, or is
%   already above it at the lowest contrast (75% correct for 2AFC).
cst = cst(:)'; p = p(:)';
pMid = guess + (1 - guess - lapse) / 2;
ok = (max(p) > pMid) && (p(1) < pMid);

searchGrid.alpha  = logspace(log10(min(cst)), log10(max(cst)*2), 60);
searchGrid.beta   = logspace(log10(0.5), log10(10), 60);
searchGrid.gamma  = guess;
searchGrid.lambda = lapse;
NumPos = p * N;
OutOfNum = N * ones(size(cst));
params = PAL_PFML_Fit(cst, NumPos, OutOfNum, searchGrid, [1 1 0 0], @PAL_Weibull);
alpha = params(1);
beta = params(2);
end
