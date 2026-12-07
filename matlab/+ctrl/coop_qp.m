function CO = coop_qp(sys, cfg, qps)
%COOP_QP  Assemble the one-hop cooperative objective F_t (THEORY.md Section 6.2)
%   as a single global quadratic 0.5 d' Hco d + glin' d over the stacked
%   decision d = [d_1;...;d_M]. Each agent's trajectory in the cost is evaluated
%   under its NEIGHBORS' live frozen-data plans (T_m(d_m) = Sx_m d_m + Sg_m
%   Gfroz_m), so minimizing F_t is genuinely cooperative. The negotiation does
%   block-coordinate descent on this F_t (engine), which converges to the
%   centralized cooperative optimum at the linear rate rho_J (Theorem N).
%   qps{i} must carry Sx, Sg, Gfroz and the condensed cost (C.Qbar, C.Rbar).
M = sys.M; n = sys.n; m = sys.m; N = cfg.ctrl.N;
d = n + N*m; D = M*d;
E = @(i) sparse((1:d), (i-1)*d + (1:d), 1, d, D);     % d_i = E(i) * dvec
SV = [zeros(N*m, n), eye(N*m)];                        % d_i -> V_i
Hco = zeros(D); glin = zeros(D,1);
for l = 1:M
    Sxl = qps{l}.Sx; Sgl = qps{l}.Sg; Qb = qps{l}.C.Qbar; Rb = qps{l}.C.Rbar;
    ZA = Sxl * E(l);
    zb = zeros(size(Sxl,1), 1);
    for mm = sys.neigh{l}
        KA = kron(eye(N), sys.Aij{l,mm});             % (Nn x Nn)
        Sxm0 = qps{mm}.Sx(1:N*n, :);                  % d_m -> [z_m(0..N-1)]
        Sgm0 = qps{mm}.Sg(1:N*n, :);
        ZA = ZA + Sgl * KA * Sxm0 * E(mm);
        zb = zb + Sgl * KA * Sgm0 * qps{mm}.Gfroz;
    end
    EV = SV * E(l);
    Hco  = Hco  + 2*(ZA'*Qb*ZA + EV'*Rb*EV);
    glin = glin + 2*(ZA'*Qb*zb);
end
Hco = (Hco + Hco')/2;
CO.Hco = Hco; CO.glin = glin; CO.E = E; CO.d = d; CO.D = D; CO.M = M;
end
