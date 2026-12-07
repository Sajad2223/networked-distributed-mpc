function E3_learning_on_off(cfg)
%E3  Learning on/off: B2 (no learning) vs B4 (full). Plots the identifier
%   parameter-set volume trajectory (F4), reports the persistence-of-excitation
%   metric (checked numerically, never assumed), and the closed-loop cost gap to
%   the centralized oracle B1.
if nargin < 1, cfg = default_config(); end
nmc = min(cfg.exp.mc_runs, 40);
P = util.palette();
for b = {'A','B'}
    [sys, off] = get_offline(b{1}, cfg);
    volB4 = []; J4 = zeros(1,nmc); J2 = zeros(1,nmc); pe = zeros(1,nmc);
    for k = 1:nmc
        L4 = sim.closed_loop(sys, cfg, off, struct('mode','stochastic','p_sweeps',1,'seed',k,'variant','B4'));
        L2 = sim.closed_loop(sys, cfg, off, struct('mode','stochastic','p_sweeps',1,'seed',k,'variant','B2'));
        % average normalized volume trajectory across agents (relative to t=0)
        V = L4.tvol;                      % nAgents x T  (uniform length)
        Vn = mean(exp(V - V(:,1)), 1);    % per-step volume ratio, averaged over agents
        if isempty(volB4), volB4 = zeros(nmc, numel(Vn)); end
        volB4(k, 1:numel(Vn)) = Vn;
        J4(k) = L4.Jcl; J2(k) = L2.Jcl;
        pe(k) = L4.pe_min;
    end
    L1 = sim.centralized_oracle(sys, cfg, struct('seed',1));
    fprintf('E3 %s: mean Jcl B2=%.3f B4=%.3f B1(oracle)=%.3f | min PE eig=%.2e\n', ...
        b{1}, mean(J2), mean(J4), L1.Jcl, min(pe));
    save(fullfile(cfg.general.results_dir, sprintf('E3_%s.mat', b{1})), 'volB4','J2','J4','pe');

    if strcmp(b{1},'A')
        fig = figure('Visible','off'); util.figstyle(fig);
        mv = mean(volB4,1);
        h4 = plot(0:numel(mv)-1, mv, '-', 'Color', P(1,:), 'LineWidth',1.6); hold on;
        h2 = plot([0 numel(mv)-1], [1 1], '--', 'Color', P(2,:), 'LineWidth',1.4);
        legend([h4 h2], {'B4 (learning on)','B2 (learning off)'}, ...
            'Interpreter','latex','Location','east','FontSize',8);
        xlabel('time step $t$','Interpreter','latex');
        ylabel('$\Theta_i(t)$ volume ratio','Interpreter','latex');
        ylim([0 1.1]);
        title('E3/F4: parameter-set shrinkage under learning (Bench A)','Interpreter','latex','FontSize',9);
        util.savefig(fig, 'F4_theta_shrinkage', cfg);
    end
end
end
