%% PLoS_crit_writeSummary
% Concatenate the result rows of analyses 2 and 3 into one CSV:
%   Outputs/PLoS_crit_summary.csv
%
% Columns
%   analysis     : 2_x_perObserver_cSDT/_cNOM | 2_x_group_cSDT/_cNOM (shifted-criterion index) |
%                  2_corr_critShiftIndex_cSDT/_cNOM (asymmetry correlations) |
%                  2_corr_location_cSDT/_cNOM (location-level correlations, fxn_drawCorr) |
%                  3_partialCorr (controls for the c_SDT difference)
%   observer     : observer initials, or 'group'
%   measure      : quantity being summarized or correlated
%   comparison   : location / location contrast / correlation type
%   statistic    : difference, asymmetry index, median, Pearson r, Spearman rho, partial Spearman rho, ...
%   estimate     : value of the statistic
%   ci_lower, ci_upper, ci_level : bootstrap CI over observers (NaN if n/a)
%   tail         : two-tailed | one-tailed (observed direction) | one-tailed (positive)
%   p_perm       : permutation p-value (NaN if n/a)
%   n_observers  : number of observers contributing
%   units        : units of estimate and CI
%   notes        : method details

cfg = PLoS_crit_settings();
addpath(fullfile(cfg.critDir, 'fxn'));

load(fullfile(cfg.outDir, 'PLoS_crit2_corrAsym.mat'), 'T_crit2');
load(fullfile(cfg.outDir, 'PLoS_crit3_partialCorr.mat'), 'T_crit3');

T_summary = [T_crit2; T_crit3];
writetable(T_summary, cfg.fileSummaryCSV);
fprintf('Wrote %d rows to %s\n', height(T_summary), cfg.fileSummaryCSV);
