function h = newFigure(w, hgt)
%NEWFIGURE  figure of given size (cm) with Times fonts
h = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w hgt]);
set(h, 'DefaultAxesFontName', 'Times', 'DefaultTextFontName', 'Times', ...
       'DefaultAxesFontSize', 9, 'DefaultTextFontSize', 9);
end
