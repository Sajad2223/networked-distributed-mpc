function qp = local_qp(off, sys, cfg, i, x_i, Gfroz, zprev)
%LOCAL_QP  Build the local OCP P_i(t) as a condensed QP (THEORY.md Section 4.3).
%   Decision d = [z0; V], V = [v(0);...;v(N-1)]. Nominal trajectory
%   Z = Sx d + Sg Gfroz with the FROZEN coupling Gfroz (this fixes the feasible
%   set V_i(t); negotiation changes only the cost, never the constraints).
%   Returns a struct with the constant Hessian H, the linear-term builder fG,
%   the fixed inequality constraints (Aineq d <= bineq), and trajectory maps.
N = cfg.ctrl.N; n = sys.n; m = sys.m;
% reuse a cached condensation when the active model is unchanged (B2/B3 never
% change it; B4 changes it slowly). Cache keyed by agent + rounded theta_a.
persistent CC KEY
if isempty(CC)
    CC = containers.Map('KeyType','char','ValueType','any');
    KEY = containers.Map('KeyType','char','ValueType','any');
end
ck = sprintf('%s_%d_%d', sys.name, sys.M, i);
key = round(off.theta_a{i}(:)*1e6);
if ~isKey(CC, ck) || numel(KEY(ck))~=numel(key) || any(KEY(ck) ~= key)
    [A,B] = util.model_eval(sys, i, off.theta_a{i});
    CC(ck) = ctrl.condense(A, B, N, sys.Q{i}, sys.R{i}, off.P{i});
    KEY(ck) = key;
end
C = CC(ck);
gconst = C.Sg * Gfroz;                 % constant coupling contribution to Z (=(N+1)n)

E0  = [eye(n), zeros(n, N*m)];         % selects z0 from d
SxK = @(k) C.Sx(k*n + (1:n), :);       % d -> z(k)
gk  = @(k) gconst(k*n + (1:n));        % constant part of z(k)
Vk  = @(k) [zeros(m,n), kron((0:N-1)==k, eye(m))];  % d -> v(k)

Ai = []; bi = [];
% F1: x_i - z0 in E_i = {H_E e <= psi_E}  (H_E (x_i - E0 d) <= psi_E)
HE = off.HE{i}; psiE = off.psiE{i};
Ai = [Ai; -HE*E0];               bi = [bi; psiE - HE*x_i];
% F3: |z(k)| <= x_max - sX - gamma(k),  k=0..N-1
for k = 0:N-1
    bk = sys.X{i}.r - off.sX{i} - off.gam{i}(:,k+1);
    Ai = [Ai;  SxK(k); -SxK(k)];   bi = [bi; bk - gk(k); bk + gk(k)]; %#ok<AGROW>
end
% F4: |v(k)| <= u_max - sU - gamma_v(k)
for k = 0:N-1
    ck = sys.U{i}.r - off.sU{i} - off.gamv{i}(:,k+1);
    Vsel = Vk(k);
    Ai = [Ai; Vsel; -Vsel];        bi = [bi; ck; ck]; %#ok<AGROW>
end
% F5: drift  |z(k|t) - zprev(k+1)| <= eps_z  (k=0..N-1); terminal vs A_f zprev(N)
ez = cfg.ctrl.eps_z;
if ~isempty(zprev)
    for k = 0:N-1
        zp = zprev(:, k+2);              % zprev(k+1|t-1)
        Ai = [Ai; SxK(k); -SxK(k)];     bi = [bi; ez - gk(k) + zp; ez + gk(k) - zp]; %#ok<AGROW>
    end
    zpt = off.Af{i} * zprev(:, N+1);     % A_f zprev(N|t-1)
    Ai = [Ai; SxK(N); -SxK(N)];          bi = [bi; ez - gk(N) + zpt; ez + gk(N) - zpt];
end
% F6: terminal z(N) in Xf  (H_f z(N) <= k_f)
Hf = off.Xf{i}.H; kf = off.Xf{i}.k;
Ai = [Ai; Hf*SxK(N)];                bi = [bi; kf - Hf*gk(N)];

qp.C = C; qp.Ai = Ai; qp.bi = bi; qp.gconst = gconst;
qp.n = n; qp.m = m; qp.N = N; qp.i = i;
qp.Sg = C.Sg; qp.Sx = C.Sx; qp.Gfroz = Gfroz;
end
