function off = compute_constants(sys, cfg, off)
%COMPUTE_CONSTANTS  Theorem constants and remaining conditions (Sections 4.6, 6, 8).
%   Computes: the cooperative-negotiation contraction kappa_J and sweep rate
%   rho_J (SG4 = kappa_J < 1); the terminal drift budget SG3; an ISS
%   ultimate-set size proxy (Theorem 2). Stores a summary in off.consts for
%   the auto-generated constants table.
M = sys.M; n = sys.n; m = sys.m; N = cfg.ctrl.N; w = cfg.ctrl.jacobi_w;
ez = cfg.ctrl.eps_z; delta = cfg.net.delta;

%% ---- SG3: terminal drift budget (Section 4.6) ----
% sum_k eta_k(|A_k| + |B_k||Kf|) xf + Lbar f(N-1) + gbar_i  <=  eps_z * 1
off.SG3_slack = inf;
for i = 1:M
    xf = off.xf_radius{i};
    term = zeros(n,1); eta = sys.Theta0{i}.r;
    for k = 1:sys.q(i)
        term = term + eta(k)*( abs(sys.Ak{i}{k}) + abs(sys.Bk{i}{k})*abs(off.Kf{i}) )*xf;
    end
    gbar = zeros(n,1);
    for j = sys.neigh{i}
        zbar = max(sys.X{j}.r, off.Mf(j)*off.xf_radius{j}) + off.Mf(j)*(delta/2)*ones(n,1);
        gbar = gbar + abs(sys.Aij{i,j})*zbar;
    end
    lhs = term + off.Lbar{i}*off.fdev{i}(:,N) + gbar;
    off.SG3_slack = min(off.SG3_slack, min(ez - lhs));
end
fprintf('  [constants] SG3 min slack (eps_z - terminal drift) = %.4f %s\n', ...
    off.SG3_slack, tern(off.SG3_slack>=0,'(OK)','(WARN: terminal F5 may bind)'));

%% ---- cooperative Hessian, kappa_J, rho_J (Theorem N / SG4) ----
% Build per-agent condensed nominal model, then the one-hop cooperative Hessian.
d = n + N*m;                       % decision size per agent
Cc = cell(1,M); W = cell(1,M); Tj = cell(1,M);
for i = 1:M
    Cc{i} = ctrl.condense(sys.A0{i}, sys.B0{i}, N, sys.Q{i}, sys.R{i}, off.P{i});
    W{i}  = Cc{i}.Sx' * Cc{i}.Qbar * Cc{i}.Sg;      % (d x N n)
    Tj{i} = Cc{i}.Sx(1:N*n, :);                      % d-> [z(0..N-1)]  (N n x d)
end
Hco = zeros(M*d);
for i = 1:M
    bi = (i-1)*d + (1:d);
    Hco(bi,bi) = Hco(bi,bi) + 2*Cc{i}.H;            % diagonal 2H_i
    for j = sys.neigh{i}
        bj = (j-1)*d + (1:d);
        Mij = kron(eye(N), sys.Aij{i,j}) * Tj{j};   % (N n x d)
        blk = 2 * W{i} * Mij;                        % (d x d), J_i d_i-d_j cross
        Hco(bi,bj) = Hco(bi,bj) + blk;
        Hco(bj,bi) = Hco(bj,bi) + blk';
    end
end
Hco = (Hco+Hco')/2;
Dblk = zeros(M*d);
for i = 1:M, bi=(i-1)*d+(1:d); Dblk(bi,bi) = 2*Cc{i}.H; end
Cblk = Hco - Dblk;
Dh = sqrtm_blk(Dblk, d, M);
KK = Dh \ Cblk / Dh;  KK = (KK+KK')/2;
off.kappaJ = norm(KK, 2);
off.rhoJ   = (1-w) + w*off.kappaJ;
fprintf('  [constants] kappa_J = %.4f  rho_J(w=%.2f) = %.4f  %s\n', ...
    off.kappaJ, w, off.rhoJ, tern(off.kappaJ<1,'(SG4 OK)','(SG4 FAIL)'));
assert(off.kappaJ < 1, 'compute_constants: SG4 kappa_J >= 1 (negotiation may not contract)');

%% ---- ISS ultimate-set size proxy (Theorem 2) ----
% size of the rigid tube (max P-radius mapped to Euclidean) + nominal floor proxy
off.tube_eucl = zeros(1,M);
for i = 1:M
    Vi = util.poly_vertices_2d(off.HE{i}, off.psiE{i});
    off.tube_eucl(i) = max(vecnorm(Vi,2,1));
end
off.iss_tube = max(off.tube_eucl);

%% ---- summary for the constants table ----
c.name = sys.name;
c.M = M; c.n = n; c.N = N;
c.a_bar = off.a_bar;
c.lambda = [min(off.lambda) max(off.lambda)];
c.SG1 = off.SG1_rho;
c.SG2_slack = off.SG2_slack;
c.SG3_slack = off.SG3_slack;
c.kappaJ = off.kappaJ;
c.rhoJ = off.rhoJ;
c.rhoE = [min(off.rhoE) max(off.rhoE)];
c.tube_eucl = off.iss_tube;
c.eps_z = ez; c.delta = delta;
c.tau_bar = cfg.net.tau_bar; c.d_bar = cfg.net.d_bar; c.T_bar = cfg.net.T_bar;
off.consts = c;
end

% ===================================================================
function S = sqrtm_blk(Dblk, d, M)
% block-diagonal inverse-sqrt-friendly sqrt (D is block diagonal SPD)
S = zeros(size(Dblk));
for i = 1:M
    bi = (i-1)*d + (1:d);
    S(bi,bi) = sqrtm(Dblk(bi,bi));
end
end

function s = tern(c,a,b); if c, s=a; else, s=b; end; end
