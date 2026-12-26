function save_figure(fig, name, C)
% SAVE_FIGURE Export a figure to C.FIG_DIR as PNG and SVG, then close it.
set(findall(fig, '-property', 'FontName'), 'FontName', C.FONT);
f = fullfile(C.FIG_DIR, char(name));
exportgraphics(fig, [f '.png'], 'Resolution', C.DPI, 'BackgroundColor', 'white');
print(fig, [f '.svg'], '-dsvg', '-vector');
close(fig);
end
