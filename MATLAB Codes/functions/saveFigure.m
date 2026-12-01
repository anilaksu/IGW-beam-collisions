function saveFigure(h, P, name, w, hgt)
%SAVEFIGURE  write a figure as JPEG (600 dpi) to the figs folder
% All figures of the manuscript are JPEG files in the figs folder, figs/<name>.jpg, which
% NonlinearSecondaryIGW.tex includes directly.  MATLAB prints the JPEG at 600 dpi.  Octave
% prints a vector PDF (gl2ps) and converts it with pdftoppm (poppler), which renders fonts and
% lines more cleanly than its JPEG driver; figures with images or 3-D surfaces are rendered at
% 600 dpi and converted with ImageMagick.  Without these tools the JPEG is printed directly.
% P.png: also write a PNG preview.  Compatible with MATLAB R2015a and Octave.
set(h, 'PaperUnits', 'centimeters', 'PaperSize', [w hgt], 'PaperPositionMode', 'manual', ...
       'PaperPosition', [0 0 w hgt], 'InvertHardcopy', 'off');
jpgFile = fullfile(P.figDir, [name '.jpg']);
if P.png, print(h, fullfile(P.figDir, [name '.png']), '-dpng', '-r600'); end
done = false;
if exist('OCTAVE_VERSION', 'builtin')
    raster = ~isempty(findobj(h, 'Type', 'image')) || (~isempty(findobj(h, 'Type', 'patch')) && ~isempty(findobj(h, 'Type', 'light'))) ...
             || ~isempty(findobj(h, 'Type', 'surface'));
    tmp = tempname;
    if raster
        print(h, [tmp '.png'], '-dpng', '-r600');
        st = system(sprintf('convert "%s.png" -quality 92 "%s"', tmp, jpgFile));
        delete([tmp '.png']);
    else
        print(h, [tmp '.pdf'], '-dpdf', '-r600');
        st = system(sprintf('pdftoppm -r 600 -jpeg -jpegopt quality=92 -singlefile "%s.pdf" "%s"', tmp, fullfile(P.figDir, name)));
        delete([tmp '.pdf']);
    end
    done = (st == 0);
end
if ~done, print(h, jpgFile, '-djpeg', '-r600'); end
fprintf('    saved %s.jpg\n', name);
end
