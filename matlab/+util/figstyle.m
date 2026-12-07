function ax = figstyle(fig)
%FIGSTYLE  Consistent figure styling: fonts, sizes, colorblind-safe palette.
%   Returns the current axes after applying the house style. Figures are
%   created invisible and saved as vector PDF via util.savefig.
if nargin < 1, fig = gcf; end
set(fig, 'Color', 'w', 'Units', 'inches', 'Position', [1 1 4.2 3.0]);
ax = gca;
set(ax, 'FontName', 'Helvetica', 'FontSize', 9, 'LineWidth', 0.7, ...
    'Box', 'on', 'TickDir', 'out', 'XGrid', 'on', 'YGrid', 'on', ...
    'GridAlpha', 0.12);
set(ax, 'ColorOrder', util.palette());
end
