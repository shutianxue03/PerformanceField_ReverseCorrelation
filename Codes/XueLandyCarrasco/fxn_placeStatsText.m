function fxn_placeStatsText(h)
%fxn_placeStatsText  Put the stats text box of fxn_drawCorrAsym in a corner
% where it does not hide data.
%   h: figure or axes handle. Looks for text objects tagged 'statsCorrAsym'
%   whose UserData holds the data to keep clear (fields mk = [x y] of the
%   markers, bar = [x y] of points sampled along the CI bars, data units).
%
% Corners are tried in order (lower left = original default, upper left,
% lower right, upper right); the first that covers no marker and no CI bar
% wins, otherwise the one covering the fewest markers, then bars. If every
% corner covers a marker, the white background is dropped so no observer
% is hidden. Call it again after changing the axes size or limits (e.g.
% just before exporting), since the box's size relative to the data
% depends on the final layout.
hT = findall(h, 'Type', 'text', 'Tag', 'statsCorrAsym');
corners = {[0.05 0.02], 'left', 'bottom'; [0.05 0.98], 'left', 'top'; ...
           [0.95 0.02], 'right', 'bottom'; [0.95 0.98], 'right', 'top'};
padMk = 0.03;    % marker radius, normalized axes units (approx.)
safety = 1.05;   % small margin around the measured text extent
for k = 1:numel(hT)
    t = hT(k); ax = ancestor(t, 'axes'); D = t.UserData;
    xl = xlim(ax); yl = ylim(ax);
    toNorm = @(P) [(P(:, 1) - xl(1)) / diff(xl), (P(:, 2) - yl(1)) / diff(yl)];
    ptsMk = toNorm(D.mk); ptsBar = toNorm(D.bar);
    set(t, 'BackgroundColor', 'w');
    nHitMk = inf(1, 4); nHitBar = inf(1, 4);
    for iC = 1:size(corners, 1)
        set(t, 'Units', 'normalized', 'Position', [corners{iC, 1} 0], ...
            'HorizontalAlignment', corners{iC, 2}, 'VerticalAlignment', corners{iC, 3});
        drawnow;
        ext = t.Extent; w = ext(3) * safety; hgt = ext(4) * safety;
        if strcmp(corners{iC, 2}, 'left'), x0 = ext(1); else, x0 = ext(1) + ext(3) - w; end
        if strcmp(corners{iC, 3}, 'bottom'), y0 = ext(2); else, y0 = ext(2) + ext(4) - hgt; end
        inBox = @(P) P(:, 1) > x0 - padMk & P(:, 1) < x0 + w + padMk & P(:, 2) > y0 - padMk & P(:, 2) < y0 + hgt + padMk;
        nHitMk(iC) = nnz(inBox(ptsMk)); nHitBar(iC) = nnz(inBox(ptsBar));
        if nHitMk(iC) == 0 && nHitBar(iC) == 0, break; end
    end
    [~, iBest] = min(nHitMk * 1e6 + nHitBar);
    set(t, 'Position', [corners{iBest, 1} 0], 'HorizontalAlignment', corners{iBest, 2}, ...
        'VerticalAlignment', corners{iBest, 3});
    if nHitMk(iBest) > 0, set(t, 'BackgroundColor', 'none'); end
end
end
