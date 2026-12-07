function cfg = default_config()
%DEFAULT_CONFIG Every tunable of the project in one struct.
%
% Sections:
%   .general    run control, RNG, parallelism
%   .net        communication imperfection bounds (N1-N4)
%   .ctrl       controller, horizon, negotiation, promise drift
%   .id         set-membership identification
%   .tube       mRPI computation tolerances
%   .benchA     chain of M=8 mass-spring-damper carts
%   .benchB     6-zone coupled thermal network
%   .exp        experiment-level settings (Monte Carlo counts, sweeps)
%
% Notation mapping: see NOTATION.md (kept in sync with THEORY.md).

%% ---------------- general ----------------
cfg.general.use_parfor   = true;    % Parallel Computing Toolbox present; set false for plain for-loops
cfg.general.results_dir  = fullfile(project_root(), 'results');
cfg.general.figures_dir  = fullfile(project_root(), 'paper', 'figures');
cfg.general.tables_dir   = fullfile(project_root(), 'paper', 'tables');
cfg.general.base_seed    = 12345;   % all randomness derives from this + run index

%% ---------------- network (N1-N4) ----------------
cfg.net.tau_bar  = 2;      % N1: max delivery delay (steps)            -> \bar\tau
cfg.net.d_bar    = 2;      % N2: max consecutive dropouts per link     -> \bar d
cfg.net.T_bar    = 2;      % N3: max inter-transmission interval       -> \bar T
cfg.net.delta    = 0.005;  % N4: quantizer resolution (per coordinate) -> \delta
% Worst-case information age (Lemma 0): a_bar = tau_bar + T_bar*(d_bar+1) - 1
% computed in offline/compute_constants.m, never hard-coded elsewhere.
cfg.net.modes    = {'stochastic', 'adversarial'};   % both run in every experiment

%% ---------------- controller ----------------
cfg.ctrl.N        = 12;        % prediction horizon
cfg.ctrl.T_sim    = 60;        % closed-loop length (steps)
cfg.ctrl.eps_z    = 0.10;      % promise-drift budget per step          -> \varepsilon_z
cfg.ctrl.nu       = 0.002;     % active-model trust region per step      -> \nu_i
                               % (eps_z/nu sized so SG2 f(N-1)<=eps_z AND SG3 terminal
                               %  drift budget both hold for both benchmarks; offline log)
cfg.ctrl.p_sweeps = 1;         % default negotiation sweeps per step (overridden by E4/E6)
cfg.ctrl.jacobi_w = 0.5;       % convex-combination weight toward new iterate
cfg.ctrl.qp_opts  = optimoptions('quadprog', 'Algorithm', 'interior-point-convex', ...
                                 'Display', 'off', 'OptimalityTolerance', 1e-9, ...
                                 'ConstraintTolerance', 1e-9);
cfg.ctrl.feas_tol = 1e-6;      % tolerance for runtime feasibility/containment assertions

%% ---------------- identification ----------------
cfg.id.enabled        = true;   % B2 baseline sets false
cfg.id.window         = 10;     % sliding regression buffer length S_w (also PE window)
cfg.id.update_every   = 1;      % incorporate new regression data every step
cfg.id.proj_reg       = 1e-8;   % regularization for point-estimate projection QP

%% ---------------- tube computation ----------------
cfg.tube.mrpi_eps     = 1e-3;   % epsilon for the (alpha, s) mRPI outer approximation
cfg.tube.alpha_max    = 0.5;    % cap on contraction alpha in the s-step test
cfg.tube.s_max        = 200;    % cap on Minkowski terms

%% ---------------- Benchmark A: mass-spring-damper chain ----------------
% M carts in a chain; cart i: position/velocity x_i = [p_i; v_i], force input u_i.
% Euler discretization with step Ts. Uncertain spring k_i and damping c_i:
%   A_ii(th) = A0 + th1*A1 + th2*A2 (affine), B_i known.
cfg.benchA.M       = 8;
cfg.benchA.n       = 2;        % n_i
cfg.benchA.m       = 1;        % m_i
cfg.benchA.Ts      = 0.1;
% NOTE (2026-06-13): parameters retuned so the rigid ellipsoidal tube (operator-
% approved fallback, THEORY.md R13) is feasible: modest learnable uncertainty,
% weak coupling (SG1 margin), generous constraints. See THEORY.md changelog.
cfg.benchA.mass    = 1.0;
cfg.benchA.k0      = 2.0;      % nominal spring
cfg.benchA.c0      = 1.0;      % nominal damper
cfg.benchA.kc      = 0.025;    % coupling spring (weak: SG1 and SG3 terminal budget)
cfg.benchA.theta_box = [0.06 0.04];  % Theta_i^0 (k offset +-0.06 ~3%, c offset +-0.04 ~4%)
cfg.benchA.theta_true = [0.04; -0.025]; % theta_i^* (same for all i; inside Theta_i^0)
cfg.benchA.x_max   = [2.5; 6.0];     % X_i = box(|p|<=2.5, |v|<=6)
cfg.benchA.u_max   = 12.0;           % U_i = box(|u|<=12)
cfg.benchA.w_max   = [0.004; 0.008]; % W_i box half-widths
cfg.benchA.Q       = diag([2, 0.2]);
cfg.benchA.R       = 0.05;
cfg.benchA.x0_frac = 0.45;     % initial condition as fraction of x_max (alternating sign)

%% ---------------- Benchmark B: 6-zone thermal network ----------------
% Zone i: x_i = [zone temp deviation; wall mass temp deviation], input u_i = heat flux.
% 2x3 grid graph. Uncertain envelope conductance and zone capacity (affine).
% NOTE (2026-06-13): retuned for rigid-tube feasibility (faster wall mass so the
% closed loop contracts, weak coupling for SG1). SG1 rho(Lambda+G)=0.94.
cfg.benchB.M       = 6;
cfg.benchB.n       = 2;
cfg.benchB.m       = 1;
cfg.benchB.Ts      = 0.5;      % normalized time unit
cfg.benchB.Cz      = 4.0;      % zone thermal capacity (nominal)
cfg.benchB.Cm      = 8.0;      % wall mass capacity (faster mass -> contractive closed loop)
cfg.benchB.Uzm     = 1.2;      % zone <-> mass conductance
cfg.benchB.Uze     = 0.5;      % zone <-> envelope (ambient) conductance, uncertain
cfg.benchB.Uc      = 0.025;    % zone <-> zone coupling conductance (weak: SG1/SG3)
cfg.benchB.theta_box  = [0.04 0.025];    % offsets on Uze and Uzm conductances
cfg.benchB.theta_true = [-0.025; 0.015];
cfg.benchB.x_max   = [5.0; 5.0];     % temperature deviation bounds
cfg.benchB.u_max   = 6.0;
cfg.benchB.w_max   = [0.015; 0.004];
cfg.benchB.Q       = diag([3, 0.3]);
cfg.benchB.R       = 0.05;
cfg.benchB.x0_frac = 0.45;

%% ---------------- experiments ----------------
cfg.exp.mc_runs      = 150;            % E1 Monte Carlo seeds (1200 E1 runs across both
                                       % benchmarks/modes/B2-B4). The committed figures and
                                       % tables were generated by run_all at this default;
                                       % the manuscript reads the count from the generated
                                       % tables/E1_meta.tex, so raise this for more samples.
cfg.exp.p_list       = [1 2 5 10];     % E4 negotiation sweeps
cfg.exp.delta_list   = [0.005 0.02 0.05 0.08 0.10]; % E5 quantization sweep (wide enough
                                       % to show the affine ISS-set growth; offline
                                       % conditions verified to hold over this range)
cfg.exp.bits_list    = [4 6 8 10 12];  % E6 bits per coordinate
cfg.exp.budget_bits  = [];             % E6 per-step budget; set in experiment from ranges
cfg.exp.p_inf        = 15;             % sweeps used as proxy for p = infinity in E4
                                       % (rho_J~0.5 => rho_J^14 ~ 6e-5, well converged)

end

function r = project_root()
% Folder containing this config file's parent (repo root).
r = fileparts(fileparts(mfilename('fullpath')));
end
