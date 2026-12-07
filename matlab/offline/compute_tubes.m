function off = compute_tubes(sys, cfg, off)
%COMPUTE_TUBES  Base linear ingredients and the rigid polytopic RPI tubes.
%   Implements THEORY.md Section 4.6: per-agent contraction metric (P_i, K_i,
%   lambda_i), the coupling P-gain matrix G, the ellipsoidal network small-gain
%   certificate SG1 (rho(Lambda+G)<1), and the coupled fixed-normal polytopic
%   RPI cross-sections E_i computed by a support-function fixed point. The
%   computed E_i are verified to satisfy the robust-invariance inclusion
%   A_K,i(theta_v) E_i (+) D_tot,i  subseteq  E_i  directly (a certificate
%   stronger than the sufficient SG1).
if nargin < 3, off = struct(); end
M = sys.M; n = sys.n;

%% ---- worst-case information age (Lemma 0) ----
off.a_bar = cfg.net.tau_bar + (cfg.net.d_bar + 1)*cfg.net.T_bar - 1;

%% ---- per-agent metric, gain, contraction, terminal map, envelopes ----
off.K = cell(1,M); off.P = cell(1,M); off.Af = cell(1,M);
off.lambda = zeros(1,M); off.Lbar = cell(1,M); off.Mf = zeros(1,M);
off.dtheta0 = cell(1,M);
for i = 1:M
    [Kdlqr, P] = dlqr(sys.A0{i}, sys.B0{i}, sys.Q{i}, sys.R{i});
    K = -Kdlqr;                       % u = K x convention
    off.K{i} = K; off.P{i} = (P+P')/2;
    off.Af{i} = sys.A0{i} + sys.B0{i}*K;     % nominal closed loop (theta_bar = 0)
    % contraction rate over Theta0 vertices (vertex max of an affine sigma_max)
    Si = sqrtm(off.P{i}); SiInv = inv(Si);
    V = sys.Theta0{i}.vertices();
    lam = 0; Lb = zeros(n);
    for v = 1:size(V,2)
        [A,B] = util.model_eval(sys, i, V(:,v));
        AK = A + B*K;
        lam = max(lam, norm(Si*AK*SiInv, 2));
        Lb = max(Lb, abs(AK));
    end
    off.lambda(i) = lam; off.Lbar{i} = Lb;
    assert(lam < 1, 'compute_tubes: agent %d contraction lambda=%.3f >= 1 (A3 fails)', i, lam);
    % terminal-extension amplification M_f = sup_r ||Af^r||_inf
    Mf = 1; Apow = eye(n);
    for r = 1:500
        Apow = off.Af{i} * Apow;
        Mf = max(Mf, norm(Apow, Inf));
        if norm(Apow, Inf) < 1e-10, break; end
    end
    off.Mf(i) = Mf;
    % Theta0-level parametric mismatch radius d_theta,i (box radius)
    dth = zeros(n,1); eta = sys.Theta0{i}.r;
    for k = 1:sys.q(i)
        dth = dth + 2*eta(k)*( abs(sys.Ak{i}{k})*sys.X{i}.r + abs(sys.Bk{i}{k})*sys.U{i}.r );
    end
    off.dtheta0{i} = dth;
end

%% ---- coupling P-gain matrix G and SG1 certificate ----
off.G = zeros(M);
for i = 1:M
    for j = sys.neigh{i}
        off.G(i,j) = sets.pgain(off.P{i}, sys.Aij{i,j}, off.P{j});
    end
end
off.SG1_rho = max(abs(eig(diag(off.lambda) + off.G)));
fprintf('  [tubes] SG1 rho(Lambda+G) = %.4f %s\n', off.SG1_rho, tern(off.SG1_rho<1,'(OK)','(FAIL)'));
assert(off.SG1_rho < 1, 'compute_tubes: SG1 network small-gain failed (rho=%.3f)', off.SG1_rho);

%% ---- fixed normal sets for each tube cross-section ----
off.HE = cell(1,M);
for i = 1:M
    off.HE{i} = util.dirset(off.P{i}, 16);
end

%% ---- coupled support-function fixed point for the polytopic RPI tubes ----
% psi{i}(l) = max_v h_{E_i}(A_K,i(theta_v)' H_l) + h_{D_tot,i}(H_l)
% with H_l = off.HE{i}(l,:)'. Jacobi iteration to convergence.
psi = cell(1,M);
for i = 1:M
    % initialize with the disturbance support / (1-lambda) along each normal
    psi{i} = local_Dtot_supp_init(sys, cfg, off, i) / max(1e-3, 1-off.lambda(i));
end
% precompute A_K vertices per agent
AKv = cell(1,M);
for i = 1:M
    V = sys.Theta0{i}.vertices(); AKv{i} = cell(1,size(V,2));
    for v = 1:size(V,2)
        [A,B] = util.model_eval(sys,i,V(:,v)); AKv{i}{v} = A + B*off.K{i};
    end
end

% Inflate the disturbance by (1+inf) inside the iteration so the resulting
% fixed point is STRICTLY invariant for the true disturbance, with margin
% inf * h_D > 0 per facet. The certificate below uses the true disturbance.
% This makes invariance robust to the iteration's finite stopping tolerance
% and accounts for neighbor feedback automatically (it is in the fixed point).
inf_fac = 1e-3;
maxit = 1000; tol = 1e-11;
for it = 1:maxit
    psi_new = psi; maxchg = 0;
    for i = 1:M
        Hi = off.HE{i}; mi = size(Hi,1);
        ps = zeros(mi,1);
        for l = 1:mi
            hl = Hi(l,:)';
            sv = -inf;
            for v = 1:numel(AKv{i})
                sv = max(sv, util.supp_poly(Hi, psi{i}, AKv{i}{v}'*hl));
            end
            ps(l) = sv + (1+inf_fac)*Dtot_supp(sys, cfg, off, psi, i, hl);
        end
        psi_new{i} = ps;
        maxchg = max(maxchg, max(abs(ps - psi{i}) ./ max(1, abs(ps))));
    end
    psi = psi_new;
    if maxchg < tol, break; end
    if any(cellfun(@(p) any(p > 1e6), psi))
        error('compute_tubes: tube iteration diverged (SG1 likely violated).');
    end
end
fprintf('  [tubes] RPI support fixed point converged in %d iters (maxchg %.1e)\n', it, maxchg);

%% ---- store tubes and verify the RPI inclusion directly ----
off.psiE = psi;
off.E = cell(1,M); off.rhoE = zeros(1,M);
off.sX = cell(1,M); off.sU = cell(1,M);
for i = 1:M
    off.E{i} = sets.HPoly(off.HE{i}, psi{i});       % cross-section {H e <= psi}
    % P-radius of the tube (for reporting / Theorem 2 monotonicity)
    Vi = util.poly_vertices_2d(off.HE{i}, psi{i});
    off.rhoE(i) = sqrt(max(sum((off.P{i}*Vi).*Vi,1)));
    % constraint tightenings (box X, U): support in +/- axes
    n_i = n;
    sX = zeros(n_i,1);
    for d = 1:n_i
        e = zeros(n_i,1); e(d)=1;
        sX(d) = max(util.supp_poly(off.HE{i},psi{i}, e), util.supp_poly(off.HE{i},psi{i}, -e));
    end
    off.sX{i} = sX;
    % input tightening: support of K_i E_i in +/- input axes = h_{E_i}(K' (+-e_u))
    m_i = sys.m;
    sU = zeros(m_i,1);
    for d = 1:m_i
        eu = zeros(m_i,1); eu(d)=1;
        sU(d) = max(util.supp_poly(off.HE{i},psi{i}, off.K{i}'*eu), ...
                    util.supp_poly(off.HE{i},psi{i}, off.K{i}'*(-eu)));
    end
    off.sU{i} = sU;
end

% direct certificate: A_K,i(theta_v) E_i (+) D_tot,i subseteq E_i (to tol)
worst = 0;
for i = 1:M
    Hi = off.HE{i};
    for l = 1:size(Hi,1)
        hl = Hi(l,:)';
        sv = -inf;
        for v = 1:numel(AKv{i})
            sv = max(sv, util.supp_poly(Hi, psi{i}, AKv{i}{v}'*hl));
        end
        lhs = sv + Dtot_supp(sys, cfg, off, psi, i, hl);
        worst = max(worst, lhs - psi{i}(l));
    end
end
off.rpi_residual = worst;
fprintf('  [tubes] RPI inclusion residual = %.2e (<=0 certifies invariance)\n', worst);
assert(worst < 1e-6, 'compute_tubes: RPI inclusion not certified (residual %.2e)', worst);

%% ---- re-anchoring margins f_i(k), gamma_i(k), gamma_v,i(k) (Section 4.4) ----
N = cfg.ctrl.N; ez = cfg.ctrl.eps_z; qd = cfg.net.delta/2; nu = cfg.ctrl.nu;
off.sg = cell(1,M); off.fdev = cell(1,M); off.gam = cell(1,M); off.gamv = cell(1,M);
for i = 1:M
    % per-step re-anchoring input set radius s_g,i (a box radius vector)
    sg = zeros(n,1);
    for j = sys.neigh{i}
        cj = off.Mf(j) * ((off.a_bar+1)*ez + 2*qd);   % U_j^upd box half-width scalar
        sg = sg + abs(sys.Aij{i,j}) * (cj*ones(n,1));
    end
    dhat = zeros(n,1);
    for k = 1:sys.q(i)
        dhat = dhat + abs(sys.Ak{i}{k})*sys.X{i}.r + abs(sys.Bk{i}{k})*sys.U{i}.r;
    end
    sg = sg + nu*dhat;
    off.sg{i} = sg;
    % f_i(k) = sum_{r=0}^{k-1} Lbar^r sg ; gamma_i(k)=sum f_i(r); gamma_v=sum |K| f_i(r)
    f = zeros(n, N+1); g = zeros(n, N+1); gv = zeros(sys.m, N+1);
    Lp = eye(n); acc = zeros(n,1);
    for k = 1:N
        acc = acc + Lp*sg;     % f_i(k) = f_i(k-1) + Lbar^{k-1} sg
        f(:,k+1) = acc;
        Lp = off.Lbar{i}*Lp;
    end
    for k = 1:N
        g(:,k+1)  = g(:,k)  + f(:,k);
        gv(:,k+1) = gv(:,k) + abs(off.K{i})*f(:,k);
    end
    off.fdev{i} = f; off.gam{i} = g; off.gamv{i} = gv;   % columns indexed k=0..N
end

%% ---- SG2: drift fixed point f_i(N-1) <= eps_z ----
off.SG2_slack = inf;
for i = 1:M
    off.SG2_slack = min(off.SG2_slack, min(ez - off.fdev{i}(:,N)));   % f_i(N-1) is column N (k=N-1)
end
fprintf('  [tubes] SG2 min slack (eps_z - f(N-1)) = %.4f %s\n', off.SG2_slack, tern(off.SG2_slack>=0,'(OK)','(FAIL)'));
assert(off.SG2_slack >= -1e-9, 'compute_tubes: SG2 drift fixed point failed (slack %.3f)', off.SG2_slack);
end

% ===================================================================
function d0 = local_Dtot_supp_init(sys, cfg, off, i)
% support of W_i (+) B(d_theta) along each normal of agent i (no coupling yet)
Hi = off.HE{i}; d0 = zeros(size(Hi,1),1);
for l = 1:size(Hi,1)
    hl = Hi(l,:)';
    d0(l) = sys.W{i}.support(hl) + off.dtheta0{i}'*abs(hl);
end
end

function s = Dtot_supp(sys, cfg, off, psi, i, hl)
% h_{D_tot,i}(hl) = h_W + d_theta'|hl| + sum_j [ h_{E_j}(Aij' hl)
%                   + a_bar*Mf_j*h_{Dz}(Aij'hl) + Mf_j*h_{Qd}(Aij'hl) ]
s = sys.W{i}.support(hl) + off.dtheta0{i}'*abs(hl);
ez = cfg.ctrl.eps_z; qd = cfg.net.delta/2;
for j = sys.neigh{i}
    xi = sys.Aij{i,j}' * hl;
    hEj = util.supp_poly(off.HE{j}, psi{j}, xi);
    s = s + hEj + off.a_bar*off.Mf(j)*ez*sum(abs(xi)) + off.Mf(j)*qd*sum(abs(xi));
end
end

function s = tern(c,a,b); if c, s=a; else, s=b; end; end
