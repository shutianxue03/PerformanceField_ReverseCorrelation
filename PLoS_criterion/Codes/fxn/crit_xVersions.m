function xVer = crit_xVersions(k, critTex, critUnits)
%crit_xVersions  x-axis definitions used in analysis 2.
%   k         : criterion shift used by 'critShiftIndex' (A(1).critShift); NaN if unknown
%   critTex   : TeX name of the criterion, e.g. 'c_{SDT}' (default) or 'c_{NOM}'
%   critUnits : units of the criterion, e.g. 'z units' (default) or 'a.u.'
% Fields
%   key       : used in the 'analysis' column of the CSV
%   field     : field of crit_loadAsym output
%   name      : short name for tables
%   defFmt    : definition, sprintf format with (locA, locB, locA, locB)
%   statistic : statistic name for per-observer rows
%   units     : units
%   xlabel1   : x-axis label of the asymmetry rows (sprintf with the asymmetry name)
%   xlabelTop : x-axis label of the location-level (top) row
if nargin < 1, k = nan; end
if nargin < 2 || isempty(critTex), critTex = 'c_{SDT}'; end
if nargin < 3 || isempty(critUnits), critUnits = 'z units'; end
critTxt = regexprep(critTex, '[_{}]', '');           % plain text for the CSV, e.g. 'cSDT'
strK = sprintf('%.2f', k);
xVer = struct( ...
    'key',       {'critDiff', 'critShiftIndex'}, ...
    'field',     {'critDiff', 'critShiftIndex'}, ...
    'name',      {[critTxt ' difference'], ['shifted-' critTxt ' index']}, ...
    'defFmt',    {[critTxt '(%s) - ' critTxt '(%s)%.0s%.0s'], ...
                  ['(c''(%s) - c''(%s)) / (c''(%s) + c''(%s)) x 100, c'' = ' critTxt ' + ' strK]}, ...
    'statistic', {'difference', 'asymmetry index'}, ...
    'units',     {critUnits, '%'}, ...
    'xlabel1',   {[critTex ' %s (' critUnits ')'], ['Shifted ' critTex ' %s (%%)']}, ...
    'xlabelTop', {[critTex ' (' critUnits ')'], [critTex ' (' critUnits ')']});
end
