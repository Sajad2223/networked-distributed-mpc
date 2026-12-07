function make_static_figures(cfg)
%MAKE_STATIC_FIGURES  F1 (architecture/information-flow schematic, generated
%   programmatically) and F3 (closed-loop trajectory with tube band).
if nargin < 1, cfg = default_config(); end
P = util.palette();

% ---------- F1: architecture schematic (standalone TikZ -> vector PDF) ----------
% The schematic is authored in paper/figures/src/F1_architecture.tex and compiled
% by build_F1.sh so all labels typeset correctly (MATLAB text export mangled the
% LaTeX markup). Regenerate it here for reproducibility.
here = fileparts(mfilename('fullpath'));
buildF1 = fullfile(fileparts(fileparts(here)), 'paper', 'figures', 'src', 'build_F1.sh');
if exist(buildF1, 'file')
    [st,~] = system(['bash "' buildF1 '"']);
    if st ~= 0, warning('make_static_figures:F1', 'build_F1.sh failed; F1 PDF not refreshed'); end
end

% ---------- F3: closed-loop trajectory with tube band (Bench A, agent 1) ----------
[sys, off] = get_offline('A', cfg);
L = sim.closed_loop(sys, cfg, off, struct('mode','adversarial','p_sweeps',1,'seed',1,'variant','B4'));
T = cfg.ctrl.T_sim; tt = 0:T-1;
x1 = L.xrec{1}(1, 1:T);          % position
z1 = L.z0rec{1}(1, :);           % nominal position
rad = off.sX{1}(1);              % tube half-width in position (support tightening)
fig = figure('Visible','off'); util.figstyle(fig);
fill([tt fliplr(tt)], [z1+rad fliplr(z1-rad)], P(5,:), 'FaceAlpha',0.25,'EdgeColor','none'); hold on;
plot(tt, z1, '--','Color',P(2,:),'LineWidth',1.2);
plot(tt, x1, '-','Color',P(1,:),'LineWidth',1.4);
plot([0 T-1], [sys.X{1}.r(1) sys.X{1}.r(1)], ':','Color',P(6,:),'LineWidth',1);
plot([0 T-1], -[sys.X{1}.r(1) sys.X{1}.r(1)], ':','Color',P(6,:),'LineWidth',1);
legend({'tube $z\oplus\mathcal{E}$','nominal $z_1$','state $x_1$','constraint'}, ...
    'Interpreter','latex','Location','northeast','FontSize',8);
xlabel('time step $t$','Interpreter','latex'); ylabel('cart 1 position','Interpreter','latex');
title('E1/F3: closed-loop trajectory with tube (adversarial)','Interpreter','latex','FontSize',9);
util.savefig(fig, 'F3_trajectory_tube', cfg);

% ---------- F8: B3 (no robust margins) breaches a constraint that B4 respects ----------
% Benchmark B, where certainty-equivalence B3 violates. Find the (agent,component)
% B3 stresses most and plot B3 vs B4 against the constraint bound.
[sysB, offB] = get_offline('B', cfg);
seed = pick_violating_seed(sysB, cfg, offB);
L3 = sim.closed_loop(sysB, cfg, offB, struct('mode','adversarial','p_sweeps',1,'seed',seed,'variant','B3'));
L4 = sim.closed_loop(sysB, cfg, offB, struct('mode','adversarial','p_sweeps',1,'seed',seed,'variant','B4'));
T = cfg.ctrl.T_sim;
best_i = 1; best_d = 1; best_ex = -inf;
for i = 1:sysB.M
    for d = 1:sysB.n
        ex = max(abs(L3.xrec{i}(d,1:T))) - sysB.X{i}.r(d);
        if ex > best_ex, best_ex = ex; best_i = i; best_d = d; end
    end
end
tt = 0:T-1; bound = sysB.X{best_i}.r(best_d);
x3 = L3.xrec{best_i}(best_d,1:T); x4 = L4.xrec{best_i}(best_d,1:T);
fig = figure('Visible','off'); util.figstyle(fig);
plot(tt, x3, '-','Color',P(6,:),'LineWidth',1.5); hold on;
plot(tt, x4, '-','Color',P(1,:),'LineWidth',1.5);
plot([0 T-1], [bound bound], ':','Color',P(8,:),'LineWidth',1.2);
plot([0 T-1], -[bound bound], ':','Color',P(8,:),'LineWidth',1.2);
legend({'B3 (no robust margins)','B4 (proposed)','constraint'}, ...
    'Interpreter','latex','Location','best','FontSize',8);
xlabel('time step $t$','Interpreter','latex');
ylabel(sprintf('zone %d state %d', best_i, best_d),'Interpreter','latex');
title('E7/F8: B3 breaches a constraint that B4 respects (Bench B)','Interpreter','latex','FontSize',9);
util.savefig(fig, 'F8_b3_violation', cfg);
end

function seed = pick_violating_seed(sys, cfg, off)
% smallest seed for which B3 violates on this benchmark (adversarial mode)
seed = 1;
for s = 1:20
    L = sim.closed_loop(sys, cfg, off, struct('mode','adversarial','p_sweeps',1,'seed',s,'variant','B3'));
    if max(L.viol) > 1e-6, seed = s; return; end
end
end
