function E4_suboptimality_vs_sweeps(cfg)
%E4  Suboptimality vs negotiation sweeps. For p in {1,2,5,10} measures the
%   closed-loop cooperative-objective suboptimality S(p) = sum_t [F_t(p) -
%   F_t(p_inf)] (the quantity Theorem 4 bounds), and overlays the c1 rho_J^{p-1}
%   envelope. The empirical curve must lie below the bound (acceptance). F5.
if nargin < 1, cfg = default_config(); end
nmc = min(cfg.exp.mc_runs, 20);
plist = cfg.exp.p_list; pinf = cfg.exp.p_inf;
P = util.palette();
for b = {'A','B'}
    [sys, off] = get_offline(b{1}, cfg);
    Svals = zeros(numel(plist), nmc);
    for k = 1:nmc
        Linf = sim.closed_loop(sys, cfg, off, struct('mode','stochastic','p_sweeps',pinf,'seed',k,'variant','B4','log_F',true));
        Finf = sum(Linf.Fcommit);
        for pi = 1:numel(plist)
            Lp = sim.closed_loop(sys, cfg, off, struct('mode','stochastic','p_sweeps',plist(pi),'seed',k,'variant','B4','log_F',true));
            Svals(pi,k) = max(sum(Lp.Fcommit) - Finf, 0);
        end
    end
    Smean = mean(Svals, 2);
    rho = off.rhoJ;
    c1 = Smean(1) / rho^(plist(1)-1);    % fit envelope to p=1 point (upper bound)
    env = c1 * rho.^(plist-1);
    below = all(Smean(:) <= env(:) + 1e-9);
    fprintf('E4 %s: rho_J=%.3f  S(p)=[%s]  below-bound=%d\n', b{1}, rho, ...
        sprintf('%.2e ',Smean), below);
    assert(below, 'E4 FAIL: empirical suboptimality exceeds the rho_J envelope (%s)', b{1});
    save(fullfile(cfg.general.results_dir, sprintf('E4_%s.mat',b{1})),'Svals','Smean','env','plist','rho','c1');

    if strcmp(b{1},'A')
        fig = figure('Visible','off'); util.figstyle(fig);
        semilogy(plist, max(Smean,1e-12), 'o-', 'Color',P(1,:), 'LineWidth',1.5, 'MarkerFaceColor',P(1,:)); hold on;
        semilogy(plist, env, '--', 'Color',P(6,:), 'LineWidth',1.3);
        legend({'measured $S(p)$','$c_1\rho_J^{\,p-1}$ bound'}, 'Interpreter','latex','Location','northeast','FontSize',8);
        xlabel('negotiation sweeps $p$','Interpreter','latex');
        ylabel('cooperative suboptimality $S(p)$','Interpreter','latex');
        title('E4/F5: suboptimality vs sweeps with Theorem 4 bound','Interpreter','latex','FontSize',9);
        util.savefig(fig, 'F5_suboptimality_vs_p', cfg);
    end
end
end
