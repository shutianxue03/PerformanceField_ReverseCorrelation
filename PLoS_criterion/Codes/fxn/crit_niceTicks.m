function ticks = crit_niceTicks(vals, nTarget)
%crit_niceTicks  Evenly spaced "round" ticks that span vals with a margin.
% The first and last ticks are used as axis limits (as in fxn_drawCorrAsym).
if nargin < 2, nTarget = 5; end
vals = vals(isfinite(vals));
lo = min(vals); hi = max(vals);
if lo == hi, lo = lo - 1; hi = hi + 1; end
pad = 0.08 * (hi - lo);
lo = lo - pad; hi = hi + pad;
raw = (hi - lo) / (nTarget - 1);
mag = 10^floor(log10(raw));
steps = [1, 2, 2.5, 5, 10] * mag;
step = steps(find(steps >= raw, 1, 'first'));
ticks = (floor(lo / step) * step) : step : (ceil(hi / step) * step);
ticks = round(ticks, 10);
end
