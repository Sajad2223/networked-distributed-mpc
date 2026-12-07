function [sys, off] = get_offline(nm, cfg)
%GET_OFFLINE  Build benchmark nm and its offline ingredients, caching to
%   results/offline_<nm>.mat so experiments reuse one computation.
if nargin < 2, cfg = default_config(); end
f = fullfile(cfg.general.results_dir, sprintf('offline_%s.mat', nm));
sys = sim.build_benchmark(nm, cfg);
if exist(f, 'file')
    S = load(f);
    if isfield(S,'off') && S.off.sys.M == sys.M
        off = S.off; return;
    end
end
off = compute_tubes(sys, cfg, struct());
off = compute_terminal(sys, cfg, off);
off = compute_constants(sys, cfg, off);
off.sys = sys;
if ~exist(cfg.general.results_dir,'dir'), mkdir(cfg.general.results_dir); end
save(f, 'off', 'cfg');
end
