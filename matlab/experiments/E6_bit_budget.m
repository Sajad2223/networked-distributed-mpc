function E6_bit_budget(cfg)
%E6  Bit-budget tradeoff (Corollary 1). The per-step bound on suboptimality is
%   U(b,p) = c1 rho_J^{p-1} + c2_delta * delta(b), with delta(b) = 2 zmax/(2^b-1).
%   We measure rho_J (offline), c1 (cooperative suboptimality at p=1), and
%   c2_delta (slope of realized cost vs delta), then heat-map U over (bits, p)
%   and overlay the fixed-budget curve b = B/V(p) and its optimal split p*. F7.
if nargin < 1, cfg = default_config(); end
nmc = min(cfg.exp.mc_runs, 12);
b = 'A'; [sys, off] = get_offline(b, cfg);
N = cfg.ctrl.N; n = sys.n; Lh = (cfg.net.d_bar+1)*cfg.net.T_bar;
rho = off.rhoJ;

% c1: cooperative suboptimality at p=1 (mean over seeds)
S1 = zeros(1,nmc);
for k=1:nmc
    Lp = sim.closed_loop(sys,cfg,off,struct('mode','stochastic','p_sweeps',1,'seed',k,'variant','B4','log_F',true));
    Linf = sim.closed_loop(sys,cfg,off,struct('mode','stochastic','p_sweeps',cfg.exp.p_inf,'seed',k,'variant','B4','log_F',true));
    S1(k) = max(sum(Lp.Fcommit) - sum(Linf.Fcommit), 0);
end
c1 = mean(S1);

% c2_delta: slope of realized closed-loop cost vs delta
dl = cfg.exp.delta_list; Jd = zeros(1,numel(dl));
for di=1:numel(dl)
    c = cfg; c.net.delta = dl(di);
    sysd = sim.build_benchmark(b,c); offd = compute_tubes(sysd,c,struct());
    offd = compute_terminal(sysd,c,offd); offd = compute_constants(sysd,c,offd);
    Jk = zeros(1,nmc);
    for k=1:nmc
        L = sim.closed_loop(sysd,c,offd,struct('mode','stochastic','p_sweeps',1,'seed',k,'variant','B4'));
        Jk(k)=L.Jcl;
    end
    Jd(di)=mean(Jk);
end
pp = polyfit(dl, Jd, 1); c2d = max(pp(1), 0);     % cost-vs-delta slope (>=0)

% grid U(b,p)
bits = cfg.exp.bits_list; pg = 1:12;
zmax = max(sys.X{1}.r) * off.Mf(1);
[BB,PP] = meshgrid(bits, pg);
DELTA = 2*zmax ./ (2.^BB - 1);
U = c1 * rho.^(PP-1) + c2d * DELTA;

% fixed-budget curve: b(p) = B / V(p), V(p) = n[(N+1)p + Lh]
Btot = max(bits) * n*((N+1)*1 + Lh);              % budget = max bits at p=1
Vp = n*((N+1)*pg + Lh);  bofp = Btot ./ Vp;
deltab = 2*zmax ./ (2.^bofp - 1);
Ubudget = c1*rho.^(pg-1) + c2d*deltab;
[~, pstar] = min(Ubudget);

fprintf('E6: rho_J=%.3f c1=%.3e c2_delta=%.3e  optimal split p*=%d (budget=%d bits)\n', ...
    rho, c1, c2d, pg(pstar), Btot);
save(fullfile(cfg.general.results_dir,'E6.mat'),'bits','pg','U','bofp','Ubudget','pstar','rho','c1','c2d','Btot');

P = util.palette();
fig = figure('Visible','off'); util.figstyle(fig);
imagesc(bits, pg, log10(U)); set(gca,'YDir','normal'); colormap(parula); cb=colorbar;
cb.Label.String = '$\log_{10} U(b,p)$'; cb.Label.Interpreter='latex';
hold on;
plot(bofp, pg, '-', 'Color', P(2,:), 'LineWidth',1.8);          % fixed-budget curve
plot(bofp(pstar), pg(pstar), 'p', 'MarkerSize',12, 'MarkerFaceColor',P(6,:), 'MarkerEdgeColor','w');
xlabel('bits per coordinate $b$','Interpreter','latex');
ylabel('negotiation sweeps $p$','Interpreter','latex');
title('E6/F7: budget bound $U(b,p)$ with optimal split','Interpreter','latex','FontSize',9);
util.savefig(fig, 'F7_bit_budget', cfg);
end
