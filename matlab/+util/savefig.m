function savefig(fig, name, cfg)
%SAVEFIG  Export a figure as a vector PDF into paper/figures.
if nargin < 3, cfg = default_config(); end
d = cfg.general.figures_dir;
if ~exist(d, 'dir'), mkdir(d); end
exportgraphics(fig, fullfile(d, [name '.pdf']), 'ContentType', 'vector');
close(fig);
end
