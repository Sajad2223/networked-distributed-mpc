function [d, plan, flag] = solve_qp(qp, Gcost, dwarm, opts)
%SOLVE_QP  Solve the local condensed QP with a (possibly cooperative) coupling
%   Gcost in the COST only; constraints are fixed in qp. Returns the decision d,
%   the committed plan (frozen-data trajectory T_i(v_i) = Sx d + Sg Gfroz), and
%   the quadprog exit flag.
if nargin < 4 || isempty(opts)
    opts = optimoptions('quadprog','Algorithm','interior-point-convex','Display','off');
end
H = 2*qp.C.H;  f = 2*qp.C.fG(Gcost);
H = (H+H')/2;
[d, ~, flag] = quadprog(H, f, qp.Ai, qp.bi, [], [], [], [], dwarm, opts);
if isempty(d)
    d = dwarm; flag = -99;     % keep warm start if solver fails (engine asserts on this)
end
Z = qp.Sx*d + qp.Sg*qp.Gfroz;          % committed frozen-data trajectory
plan.zfull = reshape(Z, qp.n, qp.N+1);
plan.v = reshape(d(qp.n+1:end), qp.m, qp.N);
plan.z0 = d(1:qp.n);
plan.d = d;
end
