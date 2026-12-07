function log = centralized_oracle(sys, cfg, opts)
%CENTRALIZED_ORACLE  Baseline B1: centralized MPC with full instantaneous
%   unquantized information and the known true parameter theta*. The
%   performance ceiling (no network, no learning, no robust tightening).
%   Solves one joint condensed QP per step over the stacked system and applies
%   the first input; disturbances still act on the plant.
M = sys.M; n = sys.n; m = sys.m; N = cfg.ctrl.N; T = cfg.ctrl.T_sim;
% joint matrices at the true parameter
A = zeros(M*n); B = zeros(M*n, M*m);
Q = zeros(M*n); R = zeros(M*m); xr = zeros(M*n,1); ur = zeros(M*m,1);
for i = 1:M
    [Aii,Bii] = util.model_eval(sys, i, sys.theta_true{i});
    ri = (i-1)*n+(1:n); ci = (i-1)*m+(1:m);
    A(ri,ri) = Aii; B(ri,ci) = Bii;
    for j = sys.neigh{i}, A(ri,(j-1)*n+(1:n)) = sys.Aij{i,j}; end
    Q(ri,ri) = sys.Q{i}; R(ci,ci) = sys.R{i}; xr(ri)=sys.X{i}.r; ur(ci)=sys.U{i}.r;
end
[~, P] = dlqr(A, B, Q, R);
C = ctrl.condense(A, B, N, Q, R, P);
% decision is V only (x0 = measured state, fixed): Z = Sz0 x0 + Sv V
opts_qp = cfg.ctrl.qp_opts;
x = zeros(M*n,1); for i=1:M, x((i-1)*n+(1:n)) = sys.x0{i}; end
Lcost = zeros(1,T);
for t = 0:T-1
    % build QP in V given current x0 = x
    Av=[]; bv=[];
    for k = 1:N
        Sxk = C.Sv(k*M*n+(1:M*n), :); gk = C.Sz0(k*M*n+(1:M*n),:)*x;
        Av = [Av; Sxk; -Sxk]; bv = [bv; xr - gk; xr + gk]; %#ok<AGROW>
    end
    for k = 0:N-1
        Vsel = zeros(M*m, N*M*m); Vsel(:, k*M*m+(1:M*m)) = eye(M*m);
        Av = [Av; Vsel; -Vsel]; bv = [bv; ur; ur]; %#ok<AGROW>
    end
    % cost in V:  J = (Sz0 x0 + Sv V)' Qbar (..) + V' Rbar V
    Hv = C.Sv'*C.Qbar*C.Sv + C.Rbar; Hv=(Hv+Hv')/2;
    fv = C.Sv'*C.Qbar*C.Sz0*x;
    [V,~,fl] = quadprog(2*Hv, 2*fv, Av, bv, [],[],[],[], [], opts_qp);
    if fl<=0 || isempty(V), V = zeros(N*M*m,1); end
    u = V(1:M*m);
    Lcost(t+1) = x'*Q*x + u'*R*u;
    % identical per-step disturbance realization as sim.closed_loop (same seed,
    % same per-agent draw order) so B1 and B2/B3/B4 see the SAME w at each seed.
    rs = RandStream('mt19937ar','Seed', opts.seed*100003 + t);
    wn = zeros(M*n,1); for i=1:M, wn((i-1)*n+(1:n)) = (2*rand(rs,n,1)-1).*sys.W{i}.r; end
    x = A*x + B*u + wn;
end
log.Jcl = sum(Lcost); log.cost = Lcost; log.variant='B1'; log.p=0; log.seed=opts.seed;
log.infeas=false; log.viol=0; log.max_age=0;
end
