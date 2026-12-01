function ax = colourBar(pos, cmap, lims, ticks, lab, horiz)
%COLOURBAR  colour bar drawn in its own axes at pos (normalized), independent of the plots
if nargin < 6, horiz = false; end
ax = axes('Position', pos);  n = size(cmap, 1);  v = linspace(lims(1), lims(2), n);
if horiz
    image(v, [0 1], reshape(cmap, [1 n 3]));  set(ax, 'YTick', [], 'XTick', ticks, 'YDir', 'normal');
    xlim(lims);  if ~isempty(lab), xlabel(lab); end
else
    image([0 1], v, reshape(cmap, [n 1 3]));  set(ax, 'XTick', [], 'YTick', ticks, 'YDir', 'normal', 'YAxisLocation', 'right');
    ylim(lims);  if ~isempty(lab), ylabel(lab); end
end
set(ax, 'FontName', 'Times', 'FontSize', 8, 'TickLength', [0 0]);  box on
end
